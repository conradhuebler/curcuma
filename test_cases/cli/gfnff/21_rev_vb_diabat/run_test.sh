#!/bin/bash

# Test: rev_vb_diabat, valence-bond diabats of an anionic SN2 system (revgfnff, opt-in, RWP-Q Q2b stage 1)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 5, 2026) - AI-generated, machine-tested; human production testing pending
#
# Structures: chloride-ch3cl.sn2-ts (Cl- + CH3Cl identity TS, D3h, BH76) and fluoride-ch3cl.sn2-complex (F- ... CH3Cl,
# BH76 fch3clcomp1). Automatic atoms: methyl C, Nu = lower-index partner (Cl 0), X = the other one.
#   1. switch absent == rev_vb_diabat '' (bitwise energy and gradient)
#   2. TS: diabats A and B differ from b2 and agree with each other within 0.5 kcal/mol (mirror images of a D3h TS)
#   3. complex F- ... CH3Cl (auto: Nu = Cl, X = F), with rev_charge_state_ref: the physical diabat B (C-Cl bonded, charge
#      on F) equals the b2 energy (one placement, 1e-8 Eh). Since Q27/Q28 (Dec 13, 2026, operator decision) the former
#      threshold check |E_A - E_B| > 5 kcal/mol is replaced by (3a) a sign check against one run with the old b2
#      (-gfnff.rev_well_tail_match_skip_h false): E_A(new) > E_A(old) and E_B(new) == E_B(old) bitwise (the tail match makes
#      the stretched C-F of diabat A less bound; the sign was pre-registered in test_cases/revgfnff_q27/PREREG.md, P1), and
#      (3b) E_A - E_B printed as a measured value without a reference claim (recorded: new -1.959, old -22.490 kcal/mol;
#      negative = unphysical order, the known stage-1 failure, docs/REV_GFNFF_Q2B_VB_DIABATS_2026-12-05.md)
#   4. explicit rev_vb_atoms equal to the automatic choice gives the same energy (bitwise)
#   5. topology_mode react is refused (error, no energy)
#   6. FD gate of the assembled surface, diabat A at the TS: max |g - g_fd| < 1e-5 Eh/A, h = 1e-4 A
# Stage 1b (Dec 5, 2026; docs/REV_GFNFF_Q2B_VB_DIABATS_2026-12-05.md "Stage 1b"):
#   7. rev_vb_contact_rep / rev_vb_bond_dissoc without rev_vb_diabat: bitwise the default (energy and gradient)
#   8. complex with rev_frag_soft_charge false (R0) + R2 + R3: physical diabat B below A by > 20 kcal/mol (measured Dec 5, 2026 on
#      the old b2: +64.9; new b2, Q27: +83.1)
#   9. R2 acts only in the diabat: A at the complex rises by > 5 kcal/mol (measured +47.9; the charged Cl at 1.85 A from C); R3 leaves the
#      physical diabat B (forced C-Cl bond at its bond length) bitwise unchanged
#  10. FD gate of the assembled surface with R0 + R2 + R3: diabat A at the TS, diabats A and B at the complex
# Preset: every run uses the default preset (b2 incl. rev_well_tail_match_skip_h true since Q23, Dec 12, 2026), except the two
# old-b2 runs of check 3a. Pinned to the old b2 from Dec 12 to Dec 13, 2026; unpinned after Q27
# (docs/REV_GFNFF_Q27_DIABAT_GAP_NEW_B2_2026-12-13.md section 4, docs/REV_GFNFF_Q28_EVB_AFTER_NEW_B2_2026-12-13.md).

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 21: revgfnff rev_vb_diabat (valence-bond diabats of SN2)"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import os, re, subprocess, sys, tempfile, shutil
B = os.environ["CURCUMA"]
TS = os.path.abspath("chloride-ch3cl.sn2-ts.xyz")
CP = os.path.abspath("fluoride-ch3cl.sn2-complex.xyz")
ANSI = re.compile(r"\x1b\[[0-9;]*m")
K = 627.5094740631
fails = 0

def sp(xyz, extra, grad=True):
    d = tempfile.mkdtemp()
    shutil.copy(xyz, os.path.join(d, "s.xyz"))
    cmd = [B, "-sp", "s.xyz", "-method", "revgfnff", "-charge", "-1",
           "-gfnff.cache_topology", "false", "-threads", "1",
           "-verbosity", "1", "-no_bmt"] + extra + (["-dump_gradient", "g.txt"] if grad else [])
    r = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=300)
    out = ANSI.sub("", r.stdout + r.stderr)
    e, G = None, None
    if os.path.exists(os.path.join(d, "g.txt")):
        txt = open(os.path.join(d, "g.txt")).read()
        me = re.search(r"# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh", txt)
        e = float(me.group(1)) if me else None
        G = [float(x) for x in "\n".join(l for l in txt.splitlines() if not l.startswith("#")).split()]
    shutil.rmtree(d, ignore_errors=True)
    return e, G, out

def check(name, ok, detail):
    global fails
    print(("PASS " if ok else "FAIL ") + name + ": " + detail)
    if not ok:
        fails += 1

A = ["-gfnff.rev_vb_diabat", "A"]
Bd = ["-gfnff.rev_vb_diabat", "B"]
CSR = ["-gfnff.rev_charge_state_ref", "true"]
OLDB2 = ["-gfnff.rev_well_tail_match_skip_h", "false"]   # b2 of Dec 6 - Dec 12, 2026 (only for check 3a)
R = {"ts_def": sp(TS, []), "ts_off": sp(TS, ["-gfnff.rev_vb_diabat", ""]), "ts_A": sp(TS, A), "ts_B": sp(TS, Bd),
     "cp_A": sp(CP, A + CSR), "cp_B": sp(CP, Bd + CSR), "cp_b2": sp(CP, CSR), "ts_Ax": sp(TS, A + ["-gfnff.rev_vb_atoms", "1,0,5"]),
     "cp_A_old": sp(CP, A + CSR + OLDB2), "cp_B_old": sp(CP, Bd + CSR + OLDB2)}
if any(v[0] is None for v in R.values()):
    check("all single points ran", False, str({k: v[0] for k, v in R.items()}))
    sys.exit(1)
E = {k: v[0] for k, v in R.items()}
check("switch absent == '' (energy, bitwise)", E["ts_def"] == E["ts_off"], f"{E['ts_def']!r} vs {E['ts_off']!r}")
check("switch absent == '' (gradient, bitwise)", R["ts_def"][1] == R["ts_off"][1], "")
dAB = (E["ts_A"] - E["ts_B"]) * K
print(f"INFO TS: b2 {E['ts_def']:.8f}, A {E['ts_A']:.8f}, B {E['ts_B']:.8f} Eh; A - b2 {(E['ts_A'] - E['ts_def']) * K:+.2f} kcal/mol")
check("TS: A and B mirror images (|E_A - E_B| < 0.5 kcal/mol)", abs(dAB) < 0.5, f"{dAB:+.4f} kcal/mol")
check("TS: diabat differs from b2 (> 0.1 kcal/mol)", abs(E["ts_A"] - E["ts_def"]) * K > 0.1, f"{(E['ts_A'] - E['ts_def']) * K:+.2f} kcal/mol")
dcp = (E["cp_A"] - E["cp_B"]) * K
dcp_old = (E["cp_A_old"] - E["cp_B_old"]) * K
check("complex: physical diabat B == b2 (1e-8 Eh)", abs(E["cp_B"] - E["cp_b2"]) < 1e-8, f"{E['cp_B']!r} vs {E['cp_b2']!r}")
check("complex: E_A(new b2) > E_A(old b2) and E_B(new) == E_B(old) bitwise (tail match on the forced C-F)",
      E["cp_A"] > E["cp_A_old"] and E["cp_B"] == E["cp_B_old"],
      f"E_A new - old {(E['cp_A'] - E['cp_A_old']) * K:+.3f} kcal/mol, E_B new - old {(E['cp_B'] - E['cp_B_old']) * K:+.3e} kcal/mol")
print(f"INFO complex F-...CH3Cl with CSR: E_A - E_B = {dcp:+.3f} kcal/mol (new b2), {dcp_old:+.3f} (old b2); "
      f"measured value, no reference (recorded Dec 13, 2026: -1.959 / -22.490; negative = unphysical order)")
check("explicit rev_vb_atoms 1,0,5 == automatic (bitwise)", E["ts_Ax"] == E["ts_A"], f"{E['ts_Ax']!r} vs {E['ts_A']!r}")
er = sp(TS, A + ["-gfnff.topology_mode", "react"])
check("topology_mode react refused", er[0] is None and "rev_vb_diabat needs a fixed topology" in er[2], "")

# FD gate of the assembled surface
def fd(xyz, extra, G, h=1e-4):
    lines = open(xyz).read().split("\n"); n = int(lines[0])
    atoms = [(l.split()[0], [float(x) for x in l.split()[1:4]]) for l in lines[2:2 + n]]
    def write(geom):
        f = tempfile.NamedTemporaryFile("w", suffix=".xyz", delete=False)
        f.write(f"{n}\n\n" + "".join(f"{e} {c[0]:.12f} {c[1]:.12f} {c[2]:.12f}\n" for e, c in geom)); f.close()
        return f.name
    dev = 0.0
    for k in range(n):
        for c in range(3):
            e = []
            for s in (1, -1):
                g = [(a, list(x)) for a, x in atoms]; g[k][1][c] += s * h
                p = write(g); e.append(sp(p, extra)[0]); os.unlink(p)
            dev = max(dev, abs((e[0] - e[1]) / (2 * h) - G[3 * k + c]))
    return dev
dev = fd(TS, A + ["-gfnff.rev_vb_atoms", "1,0,5"], R["ts_A"][1])
check("FD gate TS, diabat A (max |g - g_fd| < 1e-5 Eh/A, h = 1e-4 A)", dev < 1e-5, f"{dev:.2e} Eh/A")

# ---- stage 1b: R0 (SOFT off, existing switch), R2 contact repulsion, R3 dissociative forced bond ----
R2 = ["-gfnff.rev_vb_contact_rep", "true"]
R3 = ["-gfnff.rev_vb_bond_dissoc", "true"]
S0 = ["-gfnff.rev_frag_soft_charge", "false"]
R1b = {"ts_sw": sp(TS, R2 + R3), "cp_A_R2": sp(CP, A + CSR + R2), "cp_B_R3": sp(CP, Bd + CSR + R3),
       "cp_A_all": sp(CP, A + CSR + S0 + R2 + R3), "cp_B_all": sp(CP, Bd + CSR + S0 + R2 + R3),
       "ts_A_all": sp(TS, A + S0 + R2 + R3)}
if any(v[0] is None for v in R1b.values()):
    check("all stage-1b single points ran", False, str({k: v[0] for k, v in R1b.items()}))
    sys.exit(1)
E1 = {k: v[0] for k, v in R1b.items()}
check("R2/R3 switches without a diabat == default (energy, bitwise)", E1["ts_sw"] == E["ts_def"], f"{E1['ts_sw']!r} vs {E['ts_def']!r}")
check("R2/R3 switches without a diabat == default (gradient, bitwise)", R1b["ts_sw"][1] == R["ts_def"][1], "")
d_all = (E1["cp_A_all"] - E1["cp_B_all"]) * K
check("complex, R0+R2+R3: physical B below A by > 20 kcal/mol", d_all > 20.0, f"E_A - E_B = {d_all:+.2f} kcal/mol")
d_r2 = (E1["cp_A_R2"] - E["cp_A"]) * K
check("R2 raises diabat A at the complex by > 5 kcal/mol", d_r2 > 5.0, f"{d_r2:+.2f} kcal/mol")
check("R3 leaves the physical diabat B bitwise unchanged", E1["cp_B_R3"] == E["cp_B"], f"{E1['cp_B_R3']!r} vs {E['cp_B']!r}")
ALL = S0 + R2 + R3
for name, xyz, ex, key in (("TS, diabat A", TS, A + ALL + ["-gfnff.rev_vb_atoms", "1,0,5"], "ts_A_all"),
                           ("complex, diabat A", CP, A + CSR + ALL, "cp_A_all"),
                           ("complex, diabat B", CP, Bd + CSR + ALL, "cp_B_all")):
    dev = fd(xyz, ex, R1b[key][1])
    check(f"FD gate {name}, R0+R2+R3 (max |g - g_fd| < 1e-5 Eh/A)", dev < 1e-5, f"{dev:.2e} Eh/A")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
