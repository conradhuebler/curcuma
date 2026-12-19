#!/bin/bash

# Test: rev_share_onium_counterion (RWP-Q Q34): counter-ion check of the odd-electron clause of the onium rule
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026) - AI-generated, machine-tested; human production testing pending
# test_cases/revgfnff_q34/PREREG.md, docs/REV_GFNFF_Q34_ONIUM_ODD_ELECTRON_2026-12-19.md
#
# Structures: ammonium.ideal-td made NEUTRAL with an extra H atom 6 A away (a radical pair NH4 + H, closed-shell system,
# two odd-electron components; built in the script) and acetate-ammonium-6a (neutral ion pair NH4+ / CH3COO-).
# static revgfnff (preset b2). "on" = -gfnff.rev_share_onium_counterion true, "off" = -gfnff.rev_share_onium_rule false.
#   1. default == switch false (md5 energy + gradient, both structures)
#   2. radical pair: on == off (1e-10 Eh), and on differs from b2 by >= 10 kcal/mol (the parity clause fired under b2)
#   3. ion pair: on == b2 (md5; the acetate O is a counter-anion candidate, the onium rule stays)
#   4. FD gate (all coordinates, h = 1e-4 A) < 1e-6 Eh/A for on at the radical pair

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 38: revgfnff rev_share_onium_counterion"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import hashlib, json, os, re, shutil, subprocess, sys, tempfile
B = os.environ["CURCUMA"]
K = 627.5094740631
BASE = ["-method", "revgfnff", "-charge", "0", "-threads", "1", "-no_bmt", "-gfnff.cache_topology", "false"]
ON = ["-gfnff.rev_share_onium_counterion", "true"]
SWOFF = ["-gfnff.rev_share_onium_counterion", "false"]
RULEOFF = ["-gfnff.rev_share_onium_rule", "false"]
fails = 0

def check(name, ok, detail):
    global fails
    print(("PASS " if ok else "FAIL ") + name + ": " + detail)
    if not ok:
        fails += 1

def load(path):
    L = open(path).read().splitlines(); n = int(L[0].split()[0])
    return [l.split()[0] for l in L[2:2 + n]], [[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]]

def xyz(S, Y): return f"{len(S)}\n\n" + "".join(f"{s} {a:.12f} {b:.12f} {c:.12f}\n" for s, (a, b, c) in zip(S, Y))

S1, Y1 = load("ammonium.ideal-td.xyz"); S1 = S1 + ["H"]; Y1 = Y1 + [[0.0, 0.0, -6.0]]   # NH4 + H, neutral
S2, Y2 = load("acetate-ammonium-6a.xyz")

def sp(extra, S, Y):
    d = tempfile.mkdtemp()
    open(f"{d}/s.xyz", "w").write(xyz(S, Y))
    p = subprocess.run([B, "-sp", "s.xyz", *BASE, *extra, "-verbosity", "0", "-dump_gradient", "g.txt"], cwd=d, capture_output=True, text=True, timeout=600)
    txt = open(f"{d}/g.txt").read() if os.path.exists(f"{d}/g.txt") else ""
    shutil.rmtree(d, ignore_errors=True)
    if not txt: return {"E": None, "md5": f"FAIL rc={p.returncode}", "G": None}
    G = [float(x) for x in "\n".join(l for l in txt.splitlines() if not l.startswith("#")).split()]
    E = float(re.search(r"# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh", txt).group(1))
    return {"E": E, "G": G, "md5": hashlib.md5(txt.encode()).hexdigest()}

def fd(extra, S, Y, G, name, hstep=1e-4):
    n = len(S); frames = []
    for k in range(3 * n):
        for sg in (1, -1):
            Z = [list(x) for x in Y]; Z[k // 3][k % 3] += sg * hstep; frames.append(Z)
    dd = tempfile.mkdtemp()
    open(f"{dd}/fd.xyz", "w").write("".join(xyz(S, Z) for Z in frames))
    subprocess.run([B, "-sp", "fd.xyz", *BASE, *extra, "-verbosity", "0", "-batch", "true", "-batch_out", "fd.jsonl"], cwd=dd, capture_output=True, text=True, timeout=600)
    Eb = {}
    if os.path.exists(f"{dd}/fd.jsonl"):
        for line in open(f"{dd}/fd.jsonl"):
            x = json.loads(line); Eb[x["frame"]] = x.get("energy_eh")
    shutil.rmtree(dd, ignore_errors=True)
    if G is None or len(Eb) != 6 * n or None in Eb.values():
        check(name, False, f"{len(Eb)} of {6 * n} displaced energies"); return
    dev = max(abs(G[k] - (Eb[2 * k] - Eb[2 * k + 1]) / (2 * hstep)) for k in range(3 * n))
    check(name + " (all coordinates, h = 1e-4 A)", dev < 1e-6, f"max |ana - FD| {dev:.2e} Eh/A")

R = {(s, a): sp(e, S, Y) for s, S, Y in (("rad", S1, Y1), ("ion", S2, Y2)) for a, e in (("b2", []), ("swoff", SWOFF), ("on", ON), ("ruleoff", RULEOFF))}
for s in ("rad", "ion"):
    h = [R[(s, a)]["md5"] for a in ("b2", "swoff")]
    check(f"default == switch false ({s})", h[0] == h[1] and not h[0].startswith("FAIL"), " ".join(x[:12] for x in h))
E = {k: r["E"] for k, r in R.items()}
if None in E.values():
    check("all single points ran", False, str(E))
else:
    check("radical pair: on == onium rule off", abs(E[("rad", "on")] - E[("rad", "ruleoff")]) < 1e-10, f"on {E[('rad', 'on')]} off {E[('rad', 'ruleoff')]}")
    d = (E[("rad", "on")] - E[("rad", "b2")]) * K
    check("radical pair: on differs from b2 by >= 10 kcal/mol", abs(d) >= 10.0, f"{d:+.2f} kcal/mol")
    check("ion pair: on == b2 (md5)", R[("ion", "on")]["md5"] == R[("ion", "b2")]["md5"], f"{R[('ion', 'on')]['md5'][:12]} {R[('ion', 'b2')]['md5'][:12]}")
fd(ON, S1, Y1, R[("rad", "on")]["G"], "FD gate on at the radical pair")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
