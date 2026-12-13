#!/bin/bash

# Test: rev_vb_evb, two-state EVB over the valence-bond diabats of an anionic SN2 system (revgfnff, opt-in, RWP-Q Q2b stage 2)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 6, 2026) - AI-generated, machine-tested; human production testing pending
# docs/REV_GFNFF_Q2B_EVB_STAGE2_2026-12-06.md
#
# Structures: chloride-ch3cl.sn2-ts (Cl- + CH3Cl identity TS, D3h) and fluoride-ch3cl.sn2-complex (F- ... CH3Cl), CSR on.
#   1. rev_vb_evb false == switch absent (bitwise energy and gradient)
#   2. the diabats inside the EVB instance equal standalone rev_vb_diabat A / B runs with R0 + R2 + R3 (1e-9 Eh)
#   3. E_EVB <= min(E_A, E_B) at the TS and the complex; E_EVB == m - sqrt(d^2 + H12^2) from the printed numbers
#   4. symmetry at the TS (Nu = X): |E_A - E_B| < 0.5 kcal/mol, c_A^2 within 0.02 of 0.5
#   5. refused with rev_vb_diabat; an attaching element without table entry (Si in place of Cl) is an error
#   6. FD gate of the assembled surface (TS and complex): max |g - g_fd| < 1e-5 Eh/A, h = 1e-4 A
# Stage 2b (Claude Generated, Dec 6, 2026, docs/REV_GFNFF_Q2B_EVB_STAGE2_2026-12-06.md section Stage 2b):
#   7. rev_vb_bond_fade / rev_vb_cn_exclude / rev_vb_evb_coupling exp given explicitly == absent (bitwise energy)
#   8. rev_vb_evb_coupling onesided: g = 1 at the TS (inside the crossing distance), g = exp(-b max(0, x)^2) at the complex
#   9. rev_vb_cn_exclude: lowers both TS diabats, selects the stage-2b h table (sqrt(h_Cl h_Cl) = 41.83 kcal/mol)
#  10. FD gates: R6 + onesided EVB at TS and complex, R5 diabat A (fade centre 1.4, width -10, active at the TS)
# Stage 2c (Claude Generated, Dec 6, 2026, section Stage 2c): selected candidate C3 (R2 rho 0.30, existing PARAM, no new code):
#  11. rev_vb_contact_rep_rho is passed from the EVB master to its diabats; FD gate of R6 + onesided + rho 0.3 at the complex
# Preset pin (Dec 13, 2026, operator decision after Q27): every run carries -gfnff.rev_well_tail_match_skip_h false (= b2 of
# Dec 6 - Dec 12, 2026), because the built-in h table of rev_vb_evb was calibrated on the diabats of that preset. Under the
# new b2 the table no longer reproduces the symmetric barriers (+8.3 to +24.5 kcal/mol, n = 7) and the I MAD of the 14
# asymmetric TS rises from 9.53 to 14.43 kcal/mol (docs/REV_GFNFF_Q27_DIABAT_GAP_NEW_B2_2026-12-13.md,
# docs/REV_GFNFF_Q28_EVB_AFTER_NEW_B2_2026-12-13.md); no check here tests the calibration itself.

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 22: revgfnff rev_vb_evb (EVB mixing of the SN2 diabats)"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import math, os, re, subprocess, sys, tempfile, shutil
B = os.environ["CURCUMA"]
TS = os.path.abspath("chloride-ch3cl.sn2-ts.xyz")
CP = os.path.abspath("fluoride-ch3cl.sn2-complex.xyz")
ANSI = re.compile(r"\x1b\[[0-9;]*m")
LINE = re.compile(r"rev_vb_evb: E_A (-?\d+\.\d+) E_B (-?\d+\.\d+) H12 (-?\d+\.\d+) Eh, c_A\^2 (\S+), g (\S+), s_Nu \+ s_X (\S+), E (-?\d+\.\d+) Eh")
K = 627.5094740631
fails = 0

def sp(xyz, extra, grad=True, verb="1"):
    d = tempfile.mkdtemp()
    shutil.copy(xyz, os.path.join(d, "s.xyz"))
    cmd = [B, "-sp", "s.xyz", "-method", "revgfnff", "-charge", "-1", "-gfnff.rev_well_tail_match_skip_h", "false",
           "-gfnff.cache_topology", "false", "-threads", "1",
           "-verbosity", verb, "-no_bmt", "-gfnff.rev_charge_state_ref", "true"] + extra + ["-dump_gradient", "g.txt"]
    r = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=300)
    out = ANSI.sub("", r.stdout + r.stderr)
    e, G = None, None
    if os.path.exists(os.path.join(d, "g.txt")):
        txt = open(os.path.join(d, "g.txt")).read()
        me = re.search(r"# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh", txt)
        e = float(me.group(1)) if me else None
        G = [float(x) for x in "\n".join(l for l in txt.splitlines() if not l.startswith("#")).split()] if grad else None
    shutil.rmtree(d, ignore_errors=True)
    return e, G, out

def check(name, ok, detail):
    global fails
    print(("PASS " if ok else "FAIL ") + name + ": " + detail)
    if not ok:
        fails += 1

EVB = ["-gfnff.rev_vb_evb", "true"]
ALL = ["-gfnff.rev_frag_soft_charge", "false", "-gfnff.rev_vb_contact_rep", "true", "-gfnff.rev_vb_bond_dissoc", "true"]
R = {"ts_def": sp(TS, []), "ts_off": sp(TS, ["-gfnff.rev_vb_evb", "false"]),
     "ts_evb": sp(TS, EVB, verb="2"), "cp_evb": sp(CP, EVB, verb="2"),
     "ts_A": sp(TS, ["-gfnff.rev_vb_diabat", "A"] + ALL, False), "ts_B": sp(TS, ["-gfnff.rev_vb_diabat", "B"] + ALL, False),
     "cp_A": sp(CP, ["-gfnff.rev_vb_diabat", "A"] + ALL, False), "cp_B": sp(CP, ["-gfnff.rev_vb_diabat", "B"] + ALL, False)}
if any(v[0] is None for v in R.values()):
    check("all single points ran", False, str({k: v[0] for k, v in R.items()}))
    sys.exit(1)
E = {k: v[0] for k, v in R.items()}
check("rev_vb_evb false == absent (energy, bitwise)", E["ts_def"] == E["ts_off"], f"{E['ts_def']!r} vs {E['ts_off']!r}")
check("rev_vb_evb false == absent (gradient, bitwise)", R["ts_def"][1] == R["ts_off"][1], "")
for s in ("ts", "cp"):
    L = LINE.findall(R[s + "_evb"][2])
    if not L:
        check(f"{s}: EVB line printed", False, ""); continue
    eA, eB, H, cA2, g, sig, eE = [float(x) for x in L[-1]]
    check(f"{s}: diabats inside the EVB == standalone rev_vb_diabat A/B + R0R2R3 (1e-9 Eh)",
          abs(eA - E[s + "_A"]) < 1e-9 and abs(eB - E[s + "_B"]) < 1e-9, f"dA {eA - E[s + '_A']:+.1e} dB {eB - E[s + '_B']:+.1e}")
    check(f"{s}: E_EVB <= min(E_A, E_B)", E[s + "_evb"] <= min(eA, eB), f"E - min = {(E[s + '_evb'] - min(eA, eB)) * K:+.3f} kcal/mol, H12 {H * K:.2f}")
    m, d = 0.5 * (eA + eB), 0.5 * (eA - eB)
    check(f"{s}: E == m - sqrt(d^2 + H12^2) (1e-9 Eh)", abs(E[s + "_evb"] - (m - math.sqrt(d * d + H * H))) < 1e-9, "")
    print(f"INFO {s}: E_A - E_B {(eA - eB) * K:+.3f} kcal/mol, H12 {H * K:.3f} kcal/mol, g {g:.4f}, c_A^2 {cA2:.4f}, s_Nu + s_X {sig:.4f}")
    if s == "ts":
        check("TS symmetry: |E_A - E_B| < 0.5 kcal/mol and c_A^2 = 0.5 +- 0.02", abs(eA - eB) * K < 0.5 and abs(cA2 - 0.5) < 0.02,
              f"{(eA - eB) * K:+.4f} kcal/mol, c_A^2 {cA2:.4f}")
er = sp(TS, EVB + ["-gfnff.rev_vb_diabat", "A"], False)
check("refused together with rev_vb_diabat", er[0] is None and "cannot be combined with rev_vb_diabat" in er[2], "")
txt = open(TS).read().split("\n"); txt[2] = "Si " + " ".join(txt[2].split()[1:])
ptmp = os.path.abspath("_p_ts.xyz"); open(ptmp, "w").write("\n".join(txt))
er = sp(ptmp, EVB, False); os.unlink(ptmp)
check("attaching element without entry is an error", er[0] is None and "no coupling entry for element Z = 14" in er[2], "")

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
                p = write(g); e.append(sp(p, extra, False)[0]); os.unlink(p)
            dev = max(dev, abs((e[0] - e[1]) / (2 * h) - G[3 * k + c]))
    return dev
for name, xyz, key in (("TS", TS, "ts_evb"), ("complex", CP, "cp_evb")):
    dev = fd(xyz, EVB, R[key][1])
    check(f"FD gate {name}, EVB (max |g - g_fd| < 1e-5 Eh/A, h = 1e-4 A)", dev < 1e-5, f"{dev:.2e} Eh/A")
# ---- stage 2b ----
DA = ["-gfnff.rev_vb_diabat", "A"] + ALL
e0 = E["ts_A"]
e1 = sp(TS, DA + ["-gfnff.rev_vb_bond_fade", "false", "-gfnff.rev_vb_cn_exclude", "false"], False)[0]
check("R5/R6 false == absent (diabat A, energy bitwise)", e1 == e0, f"{e1!r} vs {e0!r}")
e2 = sp(TS, EVB + ["-gfnff.rev_vb_evb_coupling", "exp"], False)[0]
check("rev_vb_evb_coupling exp == absent (energy bitwise)", e2 == E["ts_evb"], f"{e2!r} vs {E['ts_evb']!r}")
ONE = EVB + ["-gfnff.rev_vb_evb_coupling", "onesided"]
CNX = ONE + ["-gfnff.rev_vb_cn_exclude", "true"]
for s, xyz in (("ts", TS), ("cp", CP)):
    o = sp(xyz, ONE, verb="2"); L = LINE.findall(o[2])
    if not L:
        check(f"{s}: onesided EVB line", False, ""); continue
    eA, eB, H, cA2, g, sig, eE = [float(x) for x in L[-1]]
    s0 = 2 * 1.358930 if s == "ts" else 1.334660 + 1.358930
    b = 1.76
    gx = math.exp(-b * max(0.0, sig - s0) ** 2)
    check(f"{s}: onesided g == exp(-b max(0, x)^2) (b {b}, 1e-5)", abs(g - gx) < 1e-5, f"g {g:.6f} expected {gx:.6f}, x {sig - s0:+.4f}")
    if s == "ts":
        check("ts: onesided g == 1 inside the crossing distance", g == 1.0 and sig < s0, f"g {g}, x {sig - s0:+.4f}")
o = sp(TS, CNX, verb="2"); L = LINE.findall(o[2])
if L:
    eA, eB = float(L[-1][0]), float(L[-1][1])
    eA0 = LINE.findall(R["ts_evb"][2])[-1]
    check("R6 lowers both TS diabats", eA < float(eA0[0]) and eB < float(eA0[1]), f"dE_A {(eA - float(eA0[0])) * K:+.2f} kcal/mol")
    mh = re.search(r"sqrt\(h_Nu h_X\) = (\d+\.\d+) kcal/mol", o[2])
    check("R6 selects the stage-2b h table (Cl 41.83 kcal/mol)", mh is not None and abs(float(mh.group(1)) - 41.83) < 0.01,
          mh.group(1) if mh else "no log line")
else:
    check("R6 EVB line", False, "")
for name, xyz, extra in (("TS, R6 + onesided EVB", TS, CNX), ("complex, R6 + onesided EVB", CP, CNX),
                         ("TS, R5 diabat A (fade 1.4 / -10)", TS, DA + ["-gfnff.rev_vb_bond_fade", "true", "-gfnff.rev_vb_bond_fade_center", "1.4",
                                                                       "-gfnff.rev_vb_bond_fade_width", "-10"])):
    G = sp(xyz, extra)[1]
    dev = fd(xyz, extra, G)
    check(f"FD gate {name} (max |g - g_fd| < 1e-5 Eh/A)", dev < 1e-5, f"{dev:.2e} Eh/A")
# ---- stage 2c (Dec 6, 2026): selected candidate C3 = rev_vb_contact_rep_rho 0.30 on the 2b model, no new code ----
RHO = ["-gfnff.rev_vb_contact_rep_rho", "0.3"]
o = sp(TS, EVB + RHO, False, verb="2"); L = LINE.findall(o[2])
eA3 = sp(TS, ["-gfnff.rev_vb_diabat", "A"] + ALL + RHO, False)[0]
if L and eA3 is not None:
    eA = float(L[-1][0])
    check("rev_vb_contact_rep_rho reaches the EVB diabats (E_A == standalone diabat A with rho 0.3, 1e-9 Eh)", abs(eA - eA3) < 1e-9,
          f"{(eA - eA3):+.1e} Eh; E_A(rho 0.3) - E_A(0.345) {(eA - float(LINE.findall(R['ts_evb'][2])[-1][0])) * K:+.3f} kcal/mol")
else:
    check("rho 0.3 EVB line and standalone diabat", False, "")
G = sp(CP, CNX + RHO)[1]
dev = fd(CP, CNX + RHO, G)
check("FD gate complex, R6 + onesided EVB + rho 0.3 (max |g - g_fd| < 1e-5 Eh/A)", dev < 1e-5, f"{dev:.2e} Eh/A")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
