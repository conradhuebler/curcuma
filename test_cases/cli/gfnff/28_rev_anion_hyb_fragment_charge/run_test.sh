#!/bin/bash

# Test: rev_anion_hyb_protonated gated by the integer charge of the atom's EEQ constraint group (fragment / charge group)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 14, 2026, RWP-Q F1.22) - AI-generated, machine-tested; human production testing pending
# docs/REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md section F1.22
#
# revgfnff (preset b2), switch on vs off:
#   1. methoxide alone (q -1): on == F1.20 value -1.738640587830765 Eh (|dE| < 1e-9 Eh; F1.20 binary 1239b558 and the
#      F1.22 binary give the same md5 in the default build; another FP-contraction configuration may differ in the last bits)
#   2. methoxide + Na 6 A, q 0, no charge groups: the reference keeps both fragments neutral -> on == off (bitwise)
#   3. methoxide + Na 12 A with a group file (MeO -1, Na +1): rule fires at O, |dE(pair) - dE(alone)| < 2 kcal/mol (interaction)
#   4. methoxide + NH4 6 A, charge_groups ionpairs: rule fires at O, |dE(pair) - dE(alone)| < 2 kcal/mol
#   5. acetate + NH4 6 A (ionpairs) and the glycine zwitterion (groups NH3CH2 +1 / COO -1): carboxylate is no site -> on == off (bitwise)
#   6. ethanediolate: q -2 fires at both O; q -1 (two equivalent sites, one charge) fires at none -> on == off (bitwise)
#   7. FD gate of the assembled surface, switch on, methoxide + Na 6 A with the group file: max |g - g_fd| < 1e-5 Eh/A, h = 1e-4 A

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 28: revgfnff rev_anion_hyb_protonated by fragment charge"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import json, os, re, subprocess, sys, tempfile, shutil
B = os.environ["CURCUMA"]
X = {k: os.path.abspath(k + ".xyz") for k in ("methoxide.r2scan3c", "methoxide-na-6a", "methoxide-na-12a", "methoxide-ammonium-6a",
                                            "acetate-ammonium-6a", "glycine-zwitterion", "ethanediolate")}
ON = ["-gfnff.rev_anion_hyb_protonated", "true"]
OFF = ["-gfnff.rev_anion_hyb_protonated", "false"]
F120_MEO = -1.738640587830765
KCAL = 627.5094740631
GRP_NA = {"groups": [{"atoms": [0, 1, 2, 3, 4], "charge": -1.0}, {"atoms": [5], "charge": 1.0}]}
GRP_GLY = {"groups": [{"atoms": [0, 1, 5, 6, 7, 8, 9], "charge": 1.0}, {"atoms": [2, 3, 4], "charge": -1.0}]}
IONPAIRS = ["-gfnff.charge_groups", "ionpairs"]
fails = 0

def sp(xyz, q, extra, grp=None, grad=True, verbose=False):
    d = tempfile.mkdtemp()
    shutil.copy(xyz, os.path.join(d, "s.xyz"))
    extra = list(extra)
    if grp is not None:
        json.dump(grp, open(os.path.join(d, "groups.json"), "w")); extra += ["-gfnff.charge_groups", "groups.json"]
    cmd = [B, "-sp", "s.xyz", "-method", "revgfnff", "-charge", str(q), "-gfnff.cache_topology", "false", "-threads", "1",
           "-verbosity", "3" if verbose else "0", "-no_bmt"] + extra + ["-dump_gradient", "g.txt"]
    p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=300)
    e, G = None, None
    if os.path.exists(os.path.join(d, "g.txt")):
        txt = open(os.path.join(d, "g.txt")).read()
        me = re.search(r"# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh", txt)
        e = float(me.group(1)) if me else None
        G = [float(x) for x in "\n".join(l for l in txt.splitlines() if not l.startswith("#")).split()] if grad else None
    shutil.rmtree(d, ignore_errors=True)
    return (e, G, re.sub(r"\x1b\[[0-9;]*m", "", p.stdout)) if verbose else (e, G)

def fired(xyz, q, extra, grp=None):
    log = sp(xyz, q, ON + extra, grp, False, True)[2]
    return sorted(set(int(a) for a in re.findall(r"rev_anion_hyb_protonated: atom (\d+) \(Z=\d+, \d+ neighbours\) hyb -?\d+ -> 3", log)))

def check(name, ok, detail):
    global fails
    print(("PASS " if ok else "FAIL ") + name + ": " + detail)
    if not ok:
        fails += 1

def fd(xyz, q, extra, grp, G, h=1e-4):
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
                e.append(sp(f.name, q, extra, grp, False)[0]); os.unlink(f.name)
            dev = max(dev, abs((e[0] - e[1]) / (2 * h) - G[3 * k + c]))
    return dev

R = {}
R["meo_on"], R["meo_off"] = sp(X["methoxide.r2scan3c"], -1, ON), sp(X["methoxide.r2scan3c"], -1, OFF)
R["na6_on"], R["na6_off"] = sp(X["methoxide-na-6a"], 0, ON), sp(X["methoxide-na-6a"], 0, OFF)
R["na6g_on"] = sp(X["methoxide-na-6a"], 0, ON, GRP_NA)
R["na12g_on"], R["na12g_off"] = sp(X["methoxide-na-12a"], 0, ON, GRP_NA), sp(X["methoxide-na-12a"], 0, OFF, GRP_NA)
R["nh4_on"], R["nh4_off"] = sp(X["methoxide-ammonium-6a"], 0, ON + IONPAIRS), sp(X["methoxide-ammonium-6a"], 0, OFF + IONPAIRS)
R["ac_on"], R["ac_off"] = sp(X["acetate-ammonium-6a"], 0, ON + IONPAIRS), sp(X["acetate-ammonium-6a"], 0, OFF + IONPAIRS)
R["gly_on"], R["gly_off"] = sp(X["glycine-zwitterion"], 0, ON, GRP_GLY), sp(X["glycine-zwitterion"], 0, OFF, GRP_GLY)
R["ed1_on"], R["ed1_off"] = sp(X["ethanediolate"], -1, ON), sp(X["ethanediolate"], -1, OFF)
R["ed2_on"], R["ed2_off"] = sp(X["ethanediolate"], -2, ON), sp(X["ethanediolate"], -2, OFF)
if any(v[0] is None for v in R.values()):
    check("all single points ran", False, str({k: v[0] for k, v in R.items()}))
    sys.exit(1)
E = {k: v[0] for k, v in R.items()}
same = lambda a, b: E[a] == E[b] and R[a][1] == R[b][1]
dmeo = (E["meo_on"] - E["meo_off"]) * KCAL
check("methoxide alone: on == F1.20 value", abs(E["meo_on"] - F120_MEO) < 1e-9, f"{E['meo_on']!r} vs {F120_MEO!r}")
check("methoxide alone: the rule changes the energy", abs(dmeo) > 1.0, f"{dmeo:+.4f} kcal/mol")
check("methoxide + Na 6 A, q 0, no groups (both fragments neutral): on == off (bitwise)", same("na6_on", "na6_off"), f"{E['na6_on']!r} vs {E['na6_off']!r}")
d12 = (E["na12g_on"] - E["na12g_off"]) * KCAL
check("methoxide + Na 12 A, groups: |dE(pair) - dE(alone)| < 2 kcal/mol", abs(d12 - dmeo) < 2.0, f"{d12:+.4f} vs {dmeo:+.4f} kcal/mol")
check("methoxide + Na 12 A, groups: rule fires at O (atom 4) only", fired(X["methoxide-na-12a"], 0, [], GRP_NA) == [4], "")
dn = (E["nh4_on"] - E["nh4_off"]) * KCAL
check("methoxide + NH4 6 A, ionpairs: |dE(pair) - dE(alone)| < 2 kcal/mol", abs(dn - dmeo) < 2.0, f"{dn:+.4f} vs {dmeo:+.4f} kcal/mol")
check("methoxide + NH4 6 A, ionpairs: rule fires at O (atom 4) only", fired(X["methoxide-ammonium-6a"], 0, IONPAIRS) == [4], "")
check("acetate + NH4 6 A, ionpairs (carboxylate no site): on == off (bitwise)", same("ac_on", "ac_off"), f"{E['ac_on']!r} vs {E['ac_off']!r}")
check("glycine zwitterion, groups NH3CH2 +1 / COO -1: on == off (bitwise)", same("gly_on", "gly_off"), f"{E['gly_on']!r} vs {E['gly_off']!r}")
check("ethanediolate q -2: rule fires at both O (atoms 2, 3)", fired(X["ethanediolate"], -2, []) == [2, 3] and E["ed2_on"] != E["ed2_off"], "")
check("ethanediolate q -1 (two equivalent sites, one charge): none fires, on == off (bitwise)",
      fired(X["ethanediolate"], -1, []) == [] and same("ed1_on", "ed1_off"), f"{E['ed1_on']!r} vs {E['ed1_off']!r}")
dev = fd(X["methoxide-na-6a"], 0, ON, GRP_NA, R["na6g_on"][1])
check("FD gate methoxide + Na 6 A, groups, switch on (max |g - g_fd| < 1e-5 Eh/A, h = 1e-4 A)", dev < 1e-5, f"{dev:.2e} Eh/A")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
