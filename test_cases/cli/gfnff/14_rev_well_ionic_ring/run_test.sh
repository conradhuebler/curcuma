#!/bin/bash
# Dec 1, 2026: pinned to -gfnff.rev_preset b0 (preset of 7160a2e3); this test checks single switches and values recorded on that basis

# Test: revgfnff strength well, ionic-resonance depth (rev_well_strength_ionic) and bridge-ring rule of the H-O core
# softening (rev_well_mixed_hb_min_ring); both opt-in, docs/REV_GFNFF_STAGE3A.md section 2.10
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 18, 2026) - AI-generated, machine-tested; human production testing pending
#
# Probes: dimethyl ether (two C-O bonds, six C-H), the water dimer (one intermolecular O-H...O contact), methyl
# alpha-D-glucopyranoside (intramolecular 5- and 6-ring O-H...O contacts).
#   1. default revgfnff ignores both new PARAMs (bitwise); 2. strength with ionic 0 / ring 0 == strength (bitwise)
#   3. dimethyl ether: E(ionic 8) - E(strength) = -8 * 2 * (3.44 - 2.55)^2 kcal/mol (bonds below the switch: a constant)
#   4. with ionic_h the six C-H bonds add -8 * 6 * (2.55 - 2.20)^2
#   5. the ionic depth carries no force below the switch: |g(ionic) - g(strength)| < 1e-10 Eh/A
#   6. water dimer: ring rule 7 == 0 bitwise (an intermolecular contact keeps its softening)
#   7. glucoside: ring rule 7 changes the energy (5/6-ring contacts leave the softening count)
#   8. glucoside, ring 7 + ionic 8: central differences (h 5e-4 A) of 9 components against the analytic gradient
#   9. plain gfnff ignores the switches (bitwise); 10. a negative ionic depth is an error (nonzero exit)

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 14: revgfnff strength well, ionic depth and bridge-ring rule"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import os, re, subprocess, sys, tempfile, shutil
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

STR = ["-gfnff.rev_well_form", "strength"]
ION = STR + ["-gfnff.rev_well_strength_ionic", "8"]
RING = STR + ["-gfnff.rev_well_mixed_hb_min_ring", "7"]
DME, WD, GLC = "dimethyl-ether.xyz", "water-dimer.roo2.8.xyz", "methyl-a-d-glucopyranoside.xyz"
d_def, _, _, _ = sp(DME, "revgfnff", [])
d_defp, _, _, _ = sp(DME, "revgfnff", ["-gfnff.rev_well_strength_ionic", "8", "-gfnff.rev_well_mixed_hb_min_ring", "7"])
d_str, g_str, _, _ = sp(DME, "revgfnff", STR, grad=True)
d_s00, _, _, _ = sp(DME, "revgfnff", STR + ["-gfnff.rev_well_strength_ionic", "0", "-gfnff.rev_well_mixed_hb_min_ring", "0"])
d_ion, g_ion, _, _ = sp(DME, "revgfnff", ION, grad=True)
d_ionh, _, _, _ = sp(DME, "revgfnff", ION + ["-gfnff.rev_well_strength_ionic_h", "true"])
w0, _, _, _ = sp(WD, "revgfnff", STR)
w7, _, _, _ = sp(WD, "revgfnff", RING)
c0, _, _, _ = sp(GLC, "revgfnff", STR)
c7, _, _, _ = sp(GLC, "revgfnff", RING)
gf, _, _, _ = sp(DME, "gfnff", [])
gfo, _, _, _ = sp(DME, "gfnff", ION)
_, _, rc_bad, _ = sp(DME, "revgfnff", STR + ["-gfnff.rev_well_strength_ionic", "-1"])
vals = [d_def, d_defp, d_str, d_s00, d_ion, d_ionh, w0, w7, c0, c7, gf, gfo]
if None in vals or g_str is None or g_ion is None:
    check("all single points ran", False, str(vals))
    sys.exit(1)
check("default revgfnff ignores the new PARAMs (bitwise)", d_def == d_defp, f"{d_def} vs {d_defp}")
check("strength with ionic 0 and ring 0 == strength (bitwise)", d_s00 == d_str, f"{d_s00} vs {d_str}")
de = (float(d_ion) - float(d_str)) * EH2KCAL
ref = -8.0 * 2 * (3.44 - 2.55) ** 2
check("dimethyl ether: two C-O ionic depths", abs(de - ref) < 1e-4, f"{de:.6f} vs {ref:.6f} kcal/mol")
deh = (float(d_ionh) - float(d_str)) * EH2KCAL
refh = ref - 8.0 * 6 * (2.55 - 2.20) ** 2
check("dimethyl ether with ionic_h: plus six C-H", abs(deh - refh) < 1e-4, f"{deh:.6f} vs {refh:.6f} kcal/mol")
dg = max(abs(a - b) for a, b in zip(g_str, g_ion))
check("no force from the ionic depth below the switch", dg < 1e-10, f"max |dg| = {dg:.2e} Eh/A")
check("water dimer: intermolecular contact unchanged by the ring rule (bitwise)", w0 == w7, f"{w0} vs {w7}")
dc = abs(float(c7) - float(c0)) * EH2KCAL
check("glucoside: the ring rule acts on the 5/6-ring contacts", dc > 1e-3, f"|dE| = {dc:.4f} kcal/mol")
# FD gate (assembled surface) on the glucoside with both switches
L = open(GLC).read().splitlines(); n = int(L[0].split()[0])
X = [(l.split()[0], tuple(float(v) for v in l.split()[1:4])) for l in L[2:2 + n]]
BOTH = RING + ["-gfnff.rev_well_strength_ionic", "8"]
_, g0, _, _ = sp(GLC, "revgfnff", BOTH, grad=True)
h = 5e-4; worst = 0.0
hs = [a for a in range(n) if X[a][0] == "H"][:3]
for a in hs:
    for k in range(3):
        cp = [list(c) for _, c in X]; cm = [list(c) for _, c in X]
        cp[a][k] += h; cm[a][k] -= h
        _, _, _, ep = sp(None, "revgfnff", BOTH, grad=True, coords=[(e, tuple(c)) for (e, _), c in zip(X, cp)])
        _, _, _, em = sp(None, "revgfnff", BOTH, grad=True, coords=[(e, tuple(c)) for (e, _), c in zip(X, cm)])
        worst = max(worst, abs((ep - em) / (2 * h) - g0[3 * a + k]))
check("FD gate, 9 components of three H atoms", worst < 2e-5, f"max |FD - analytic| = {worst:.2e} Eh/A")
check("gfnff: switches ignored (bitwise)", gf == gfo, f"{gf} vs {gfo}")
check("negative ionic depth is an error", rc_bad != 0, f"exit code {rc_bad}")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
