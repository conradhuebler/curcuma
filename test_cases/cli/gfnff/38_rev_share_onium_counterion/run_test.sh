#!/bin/bash

# Test: rev_share_onium_counterion (RWP-Q Q34, modes Q35): counter-ion check of the odd-electron clause of the onium rule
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
# Q35 (Dec 19, 2026, mode string; test_cases/revgfnff_q35/PREREG.md K6), library structures methyl-radical.w4-11 and
# allyl-fragment.wcpt18-ts6h2o placed 6 A from NH4 along -z (P4 NH4 + CH3, P3 NH4 + C3H5, neutral):
#   5. legacy true == en and legacy false == off (md5, radical pair and ion pair)
#   6. every new mode (any, en_noparity_charged, en_neutral, any_neutral, any_q): NH4 + H == rule off (1e-10 Eh)
#   7. positive controls P3, P4: b2 differs from rule off (the parity clause fires), any / any_neutral / any_q == b2 (md5),
#      en == rule off (the registered blind spot of en)
#   8. an unknown mode is an error (no gradient file); FD gate of any_q at P3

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

# ---- Q35 modes
def mode(m): return ["-gfnff.rev_share_onium_counterion", m]
def shifted(path, dz=-6.0):
    S, Y = load(path); return S, [[a, b, c + dz] for a, b, c in Y]
S0, Y0 = load("ammonium.ideal-td.xyz")
Sm, Ym = shifted("methyl-radical.w4-11.xyz"); Sa, Ya = shifted("allyl-fragment.wcpt18-ts6h2o.xyz")
P4 = (S0 + Sm, Y0 + Ym); P3 = (S0 + Sa, Y0 + Ya)
for s, S, Y in (("rad", S1, Y1), ("ion", S2, Y2)):
    en = sp(mode("en"), S, Y); off = sp(mode("off"), S, Y)
    check(f"legacy true == en ({s})", en["md5"] == R[(s, "on")]["md5"] and not en["md5"].startswith("FAIL"), f"{en['md5'][:12]} {R[(s, 'on')]['md5'][:12]}")
    check(f"legacy false == off ({s})", off["md5"] == R[(s, "swoff")]["md5"] and not off["md5"].startswith("FAIL"), f"{off['md5'][:12]} {R[(s, 'swoff')]['md5'][:12]}")
NEWMODES = ("any", "en_noparity_charged", "en_neutral", "any_neutral", "any_q")
for m in NEWMODES:
    e = sp(mode(m), S1, Y1)["E"]
    ok = e is not None and E.get(("rad", "ruleoff")) is not None and abs(e - E[("rad", "ruleoff")]) < 1e-10
    check(f"radical pair NH4 + H: {m} == onium rule off", ok, f"{m} {e} off {E.get(('rad', 'ruleoff'))}")
PC = {}
for name, (S, Y) in (("P4 NH4+CH3", P4), ("P3 NH4+C3H5", P3)):
    r = {a: sp(x, S, Y) for a, x in (("b2", []), ("ruleoff", RULEOFF), ("en", mode("en")), ("any", mode("any")),
                                       ("any_neutral", mode("any_neutral")), ("any_q", mode("any_q")))}
    PC[name] = r
    if any(v["E"] is None for v in r.values()):
        check(f"{name}: all single points ran", False, str({a: v["md5"][:12] for a, v in r.items()})); continue
    d = (r["b2"]["E"] - r["ruleoff"]["E"]) * K
    check(f"{name}: b2 differs from rule off by >= 10 kcal/mol (parity clause fires)", abs(d) >= 10.0, f"{d:+.2f} kcal/mol")
    for m in ("any", "any_neutral", "any_q"):
        check(f"{name}: {m} == b2 (md5)", r[m]["md5"] == r["b2"]["md5"], f"{r[m]['md5'][:12]} {r['b2']['md5'][:12]}")
    check(f"{name}: en == rule off (registered blind spot)", abs(r["en"]["E"] - r["ruleoff"]["E"]) < 1e-10, f"en {r['en']['E']} off {r['ruleoff']['E']}")
bad = sp(mode("no_such_mode"), S1, Y1)
check("unknown mode is an error", bad["E"] is None, bad["md5"])
fd(mode("any_q"), P3[0], P3[1], PC["P3 NH4+C3H5"]["any_q"]["G"], "FD gate any_q at P3 NH4 + C3H5")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
