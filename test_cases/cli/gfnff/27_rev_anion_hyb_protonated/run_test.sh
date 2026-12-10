#!/bin/bash

# Test: rev_anion_hyb_protonated, anionic lone-pair site perceived with the hybridisation of its protonated valence state
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 14, 2026, RWP-Q F1.20) - AI-generated, machine-tested; human production testing pending
# docs/REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md section F1.20
#
# revgfnff (preset b2):
#   1. switch false == absent (bitwise energy and gradient), methoxide
#   2. neutral methanol: switch on == off (bitwise energy and gradient; the rule needs a negative group charge, F1.22)
#   3. F-...H2O (anion without a lone-pair site: F- has no neighbour, water O is saturated): on == off (bitwise)
#   4. methoxide, hydrosulfide, methanide: the rule fires (verbosity-3 line 'hyb h -> 3' at the O, S, C site) and the energy changes
#   5. FD gate of the assembled surface with the switch on: methoxide, hydrosulfide, methanide,
#      max |g - g_fd| < 1e-5 Eh/A, h = 1e-4 A

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 27: revgfnff rev_anion_hyb_protonated (anionic-site hybridisation)"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import os, re, subprocess, sys, tempfile, shutil
B = os.environ["CURCUMA"]
MEO, SH, CH3, MEOH, FW = (os.path.abspath(f) for f in ("methoxide.r2scan3c.xyz", "hydrosulfide.r2scan3c.xyz", "methanide.r2scan3c.xyz",
                                                        "methanol.xyz", "ahb21-fluoride-water.xyz"))
ON = ["-gfnff.rev_anion_hyb_protonated", "true"]
OFF = ["-gfnff.rev_anion_hyb_protonated", "false"]
fails = 0

def sp(xyz, q, extra, grad=True, verbose=False):
    d = tempfile.mkdtemp()
    shutil.copy(xyz, os.path.join(d, "s.xyz"))
    cmd = [B, "-sp", "s.xyz", "-method", "revgfnff", "-charge", str(q), "-gfnff.cache_topology", "false", "-threads", "1",
           "-verbosity", "3" if verbose else "1", "-no_bmt"] + extra + ["-dump_gradient", "g.txt"]
    p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=300)
    e, G = None, None
    if os.path.exists(os.path.join(d, "g.txt")):
        txt = open(os.path.join(d, "g.txt")).read()
        me = re.search(r"# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh", txt)
        e = float(me.group(1)) if me else None
        G = [float(x) for x in "\n".join(l for l in txt.splitlines() if not l.startswith("#")).split()] if grad else None
    shutil.rmtree(d, ignore_errors=True)
    return (e, G, re.sub(r"\x1b\[[0-9;]*m", "", p.stdout)) if verbose else (e, G)

def check(name, ok, detail):
    global fails
    print(("PASS " if ok else "FAIL ") + name + ": " + detail)
    if not ok:
        fails += 1

def fd(xyz, q, extra, G, h=1e-4):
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
                e.append(sp(f.name, q, extra, False)[0]); os.unlink(f.name)
            dev = max(dev, abs((e[0] - e[1]) / (2 * h) - G[3 * k + c]))
    return dev

R = {"meo_abs": sp(MEO, -1, []), "meo_off": sp(MEO, -1, OFF), "meo_on": sp(MEO, -1, ON), "sh_off": sp(SH, -1, OFF), "sh_on": sp(SH, -1, ON),
     "ch3_off": sp(CH3, -1, OFF), "ch3_on": sp(CH3, -1, ON), "meoh_off": sp(MEOH, 0, OFF), "meoh_on": sp(MEOH, 0, ON),
     "fw_off": sp(FW, -1, OFF), "fw_on": sp(FW, -1, ON)}
if any(v[0] is None for v in R.values()):
    check("all single points ran", False, str({k: v[0] for k, v in R.items()}))
    sys.exit(1)
E = {k: v[0] for k, v in R.items()}
check("switch false == absent (methoxide energy, bitwise)", E["meo_abs"] == E["meo_off"], f"{E['meo_abs']!r} vs {E['meo_off']!r}")
check("switch false == absent (methoxide gradient, bitwise)", R["meo_abs"][1] == R["meo_off"][1], "")
check("neutral methanol: on == off (energy and gradient, bitwise)", E["meoh_on"] == E["meoh_off"] and R["meoh_on"][1] == R["meoh_off"][1],
      f"{E['meoh_on']!r} vs {E['meoh_off']!r}")
check("F-...H2O (no lone-pair site): on == off (energy and gradient, bitwise)", E["fw_on"] == E["fw_off"] and R["fw_on"][1] == R["fw_off"][1],
      f"{E['fw_on']!r} vs {E['fw_off']!r}")
for name, xyz, z, k in (("methoxide", MEO, 8, "meo"), ("hydrosulfide", SH, 16, "sh"), ("methanide", CH3, 6, "ch3")):
    log = sp(xyz, -1, ON, False, True)[2]
    # one line per topology pass (the q-loop builds the topology twice): the set of re-perceived atoms must be one atom of Z
    fired = sorted(set(re.findall(r"rev_anion_hyb_protonated: atom (\d+) \(Z=(\d+), \d+ neighbours\) hyb (-?\d+) -> 3", log)))
    dE = (E[k + "_on"] - E[k + "_off"]) * 627.5094740631
    check(f"{name}: rule fires at exactly one atom, Z={z}", len(fired) == 1 and fired[0][1] == str(z), f"fired {fired}")
    check(f"{name}: energy changes with the switch", abs(dE) > 1e-6, f"{dE:+.4f} kcal/mol")
for name, xyz, key in (("methoxide", MEO, "meo_on"), ("hydrosulfide", SH, "sh_on"), ("methanide", CH3, "ch3_on")):
    dev = fd(xyz, -1, ON, R[key][1])
    check(f"FD gate {name} (max |g - g_fd| < 1e-5 Eh/A, h = 1e-4 A)", dev < 1e-5, f"{dev:.2e} Eh/A")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
