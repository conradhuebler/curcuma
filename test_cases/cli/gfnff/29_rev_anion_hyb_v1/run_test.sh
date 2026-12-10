#!/bin/bash

# Test: rev_anion_hyb_elements / rev_anion_hyb_co_fix, the narrower V1 forms of rev_anion_hyb_protonated
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 15, 2026, RWP-Q F1.23) - AI-generated, machine-tested; human production testing pending
# docs/REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md section F1.23
#
# revgfnff (preset b2):
#   1. explicit defaults (elements "", co_fix false) == rev_anion_hyb_protonated alone (bitwise energy and gradient), methoxide, hydrosulfide
#   2. the two new switches without rev_anion_hyb_protonated == off (bitwise), hydrosulfide
#   3. V1a (elements N,P): methoxide, hydrosulfide, methanide == off (bitwise, 'not changed: element' line); dimethylamide fires hyb 2 -> 3
#      and equals rev_anion_hyb_protonated alone (bitwise)
#   4. V1b (elements N,P,O,S + co_fix): hydrosulfide fires hyb 1 -> 2 (CO-rule site one step) and differs from the F1.22 rule;
#      methoxide hyb 2 -> 3 and equals the F1.22 rule (bitwise); methanide (C excluded) == off (bitwise)
#   5. unknown element symbol: nonzero exit with an error naming the symbol
#   6. FD gate of the assembled surface with V1b: methoxide, hydrosulfide, methanide; and V1a: dimethylamide;
#      max |g - g_fd| < 1e-5 Eh/A, h = 1e-4 A

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 29: revgfnff rev_anion_hyb_elements / rev_anion_hyb_co_fix (V1)"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import os, re, subprocess, sys, tempfile, shutil
B = os.environ["CURCUMA"]
X = {k: os.path.abspath(f"{k}.r2scan3c.xyz") for k in ("methoxide", "hydrosulfide", "methanide", "dimethylamide")}
P = ["-gfnff.rev_anion_hyb_protonated", "true"]
OFF = ["-gfnff.rev_anion_hyb_protonated", "false"]
DEF = P + ["-gfnff.rev_anion_hyb_elements", "", "-gfnff.rev_anion_hyb_co_fix", "false"]
V1A = P + ["-gfnff.rev_anion_hyb_elements", "N,P"]
V1B = P + ["-gfnff.rev_anion_hyb_elements", "N,P,O,S", "-gfnff.rev_anion_hyb_co_fix", "true"]
NOP = ["-gfnff.rev_anion_hyb_elements", "N,P", "-gfnff.rev_anion_hyb_co_fix", "true"]
fails = 0

def sp(xyz, extra, grad=True, verbose=False):
    d = tempfile.mkdtemp()
    shutil.copy(xyz, os.path.join(d, "s.xyz"))
    cmd = [B, "-sp", "s.xyz", "-method", "revgfnff", "-charge", "-1", "-gfnff.cache_topology", "false", "-threads", "1",
           "-verbosity", "3" if verbose else "1", "-no_bmt"] + extra + ["-dump_gradient", "g.txt"]
    p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=300)
    e, G = None, None
    if os.path.exists(os.path.join(d, "g.txt")):
        txt = open(os.path.join(d, "g.txt")).read()
        me = re.search(r"# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh", txt)
        e = float(me.group(1)) if me else None
        G = [float(x) for x in "\n".join(l for l in txt.splitlines() if not l.startswith("#")).split()] if grad else None
    shutil.rmtree(d, ignore_errors=True)
    return (e, G, re.sub(r"\x1b\[[0-9;]*m", "", p.stdout + p.stderr), p.returncode) if verbose else (e, G)

def check(name, ok, detail):
    global fails
    print(("PASS " if ok else "FAIL ") + name + ": " + detail)
    if not ok:
        fails += 1

def fired(xyz, extra):
    log = sp(xyz, extra, False, True)[2]
    return sorted(set(re.findall(r"rev_anion_hyb_protonated: atom (\d+) \(Z=(\d+), \d+ neighbours\) hyb (-?\d+) -> (\d+)", log))), log

def fd(xyz, extra, G, h=1e-4):
    lines = open(xyz).read().split("\n"); n = int(lines[0])
    atoms = [(l.split()[0], [float(x) for x in l.split()[1:4]]) for l in lines[2:2 + n]]
    dev = 0.0
    for k in range(n):
        for c in range(3):
            e = []
            for s in (1, -1):
                g = [(a, list(x)) for a, x in atoms]; g[k][1][c] += s * h
                f = tempfile.NamedTemporaryFile("w", suffix=".xyz", delete=False)
                f.write(f"{n}\n\n" + "".join(f"{a} {x[0]:.12f} {x[1]:.12f} {x[2]:.12f}\n" for a, x in g)); f.close()
                e.append(sp(f.name, extra, False)[0]); os.unlink(f.name)
            dev = max(dev, abs((e[0] - e[1]) / (2 * h) - G[3 * k + c]))
    return dev

R = {}
for k in X:
    for arm, fl in (("off", OFF), ("p", P), ("a", V1A), ("b", V1B)):
        R[(k, arm)] = sp(X[k], fl)
for k in ("methoxide", "hydrosulfide"):
    R[(k, "def")] = sp(X[k], DEF)
R[("hydrosulfide", "nop")] = sp(X["hydrosulfide"], NOP)
if any(v[0] is None for v in R.values()):
    check("all single points ran", False, str({k: v[0] for k, v in R.items()}))
    sys.exit(1)
eq = lambda a, b: R[a][0] == R[b][0] and R[a][1] == R[b][1]
dE = lambda a, b: (R[a][0] - R[b][0]) * 627.5094740631
for k in ("methoxide", "hydrosulfide"):
    check(f"1 {k}: explicit defaults == rev_anion_hyb_protonated alone (bitwise)", eq((k, "def"), (k, "p")), f"{dE((k, 'def'), (k, 'p')):+.2e} kcal/mol")
check("2 hydrosulfide: new switches without rev_anion_hyb_protonated == off (bitwise)", eq(("hydrosulfide", "nop"), ("hydrosulfide", "off")), "")
for k in ("methoxide", "hydrosulfide", "methanide"):
    check(f"3 V1a {k} == off (bitwise)", eq((k, "a"), (k, "off")), f"{dE((k, 'a'), (k, 'off')):+.2e} kcal/mol")
f, log = fired(X["hydrosulfide"], V1A)
check("3 V1a hydrosulfide: 'not changed: element' line", "not in rev_anion_hyb_elements" in log, "")
f, _ = fired(X["dimethylamide"], V1A)
check("3 V1a dimethylamide fires at N, hyb 2 -> 3", len(f) == 1 and f[0][1:] == ("7", "2", "3"), f"fired {f}")
check("3 V1a dimethylamide == rev_anion_hyb_protonated alone (bitwise)", eq(("dimethylamide", "a"), ("dimethylamide", "p")),
      f"V1a - off {dE(('dimethylamide', 'a'), ('dimethylamide', 'off')):+.3f} kcal/mol")
f, _ = fired(X["hydrosulfide"], V1B)
check("4 V1b hydrosulfide fires at S, hyb 1 -> 2 (co_fix)", len(f) == 1 and f[0][1:] == ("16", "1", "2"), f"fired {f}")
check("4 V1b hydrosulfide differs from the F1.22 rule", abs(dE(("hydrosulfide", "b"), ("hydrosulfide", "p"))) > 1e-3,
      f"V1b - off {dE(('hydrosulfide', 'b'), ('hydrosulfide', 'off')):+.3f}, F1.22 - off {dE(('hydrosulfide', 'p'), ('hydrosulfide', 'off')):+.3f} kcal/mol")
f, _ = fired(X["methoxide"], V1B)
check("4 V1b methoxide fires at O, hyb 2 -> 3", len(f) == 1 and f[0][1:] == ("8", "2", "3"), f"fired {f}")
check("4 V1b methoxide == F1.22 rule (bitwise)", eq(("methoxide", "b"), ("methoxide", "p")), "")
check("4 V1b methanide (C excluded) == off (bitwise)", eq(("methanide", "b"), ("methanide", "off")), "")
e, _, log, rc = sp(X["methoxide"], P + ["-gfnff.rev_anion_hyb_elements", "N,Q"], False, True)
check("5 unknown element symbol is an error", rc != 0 and "unknown site element 'Q'" in log, f"rc {rc}")
for k, fl, arm in (("methoxide", V1B, "b"), ("hydrosulfide", V1B, "b"), ("methanide", V1B, "b"), ("dimethylamide", V1A, "a")):
    dev = fd(X[k], fl, R[(k, arm)][1])
    check(f"6 FD gate {k} ({'V1b' if arm == 'b' else 'V1a'}, max |g - g_fd| < 1e-5 Eh/A, h = 1e-4 A)", dev < 1e-5, f"{dev:.2e} Eh/A")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
