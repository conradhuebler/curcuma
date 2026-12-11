#!/bin/bash

# Test: react_frag_heavy_split_blend, blend of the ensemble's base fragmentation at a stretched heavy-atom bond (RWP-Q Q14)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026) - AI-generated, machine-tested; human production testing pending
# docs/REV_GFNFF_Q14_BASE_FRAGMENTATION_BLEND_2026-12-20.md
#
# Structure: CH3NH- + 25 H2O (library id methylamide-water25, constructed), q -1, revgfnff react with the frag ensemble +
# proton assignment and the Q12b combination B0. Geometries: the methyl group (C2, H4-H6) moved rigidly along N->C.
#   1. library geometry (r(N-C) 1.46 A, s < 1): -sp energy + gradient md5, switch true == false == absent
#   2. -sp -batch with the topology carried frame to frame (-batch_reuse_topology true, react_check_every 1, the MD
#      situation), r(N-C) 1.80 .. 2.40 A in 0.01 A: off has the discrete plan change (largest neighbour step > 100
#      kcal/mol); on: largest step < 10 kcal/mol; E(on) == E(off) bitwise for r <= 1.84 A (s < 1) and r >= 2.32 A
#      (s >= s_max 1.25), carried and fresh; the blended energy at 2.00 A lies strictly between the two limits.
#      (Fresh single points keep a step at s = 1 with the switch on: a fresh variant perceives its own topology there.)
#   3. FD gate at r(N-C) 2.00 A (window active, lambda 0.22): -dump_gradient against central differences of fresh -sp
#      energies, h = 1e-4 A, the 6 coordinates of N1 and C2. The fresh surface there already fails the plain gate WITHOUT
#      the switch (static revgfnff 1.9e-4, split corner 6e-4 Eh/A, h-independent; docs Q14 section 4), so the switch is
#      gated by linearity: signed error(on) == (1 - lambda) error(merged: s_max 1e3) + lambda error(split: off), < 1e-6 Eh/A.
#      The plain error with the switch on is printed as information.
#   4. react_frag_heavy_split_s_max 1.0 is refused (error, no energy)

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 34: revgfnff react_frag_heavy_split_blend (blended base fragmentation at a heavy-atom bond)"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import hashlib, json, os, re, shutil, subprocess, sys, tempfile
B = os.environ["CURCUMA"]
K = 627.5094740631
BASE = ["-method", "revgfnff", "-gfnff.topology_mode", "react", "-gfnff.react_frag_charge_ensemble", "true",
        "-gfnff.react_frag_proton_assign", "true", "-gfnff.cache_topology", "false", "-gfnff.disp_c6_fused", "false",
        "-charge", "-1", "-threads", "1", "-no_bmt",
        "-gfnff.react_contact_window_pair", "true", "-gfnff.react_contact_window_pair_skip", "F-H",
        "-gfnff.react_corner_consistent", "true", "-gfnff.react_undo_energy_consistent", "true"]
ON = ["-gfnff.react_frag_heavy_split_blend", "true"]
OFF = ["-gfnff.react_frag_heavy_split_blend", "false"]
fails = 0

def check(name, ok, detail):
    global fails
    print(("PASS " if ok else "FAIL ") + name + ": " + detail)
    if not ok:
        fails += 1

L = open("methylamide-water25.xyz").read().splitlines(); n = int(L[0].split()[0])
SYM = [l.split()[0] for l in L[2:2 + n]]
X0 = [[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]]
u = [X0[1][c] - X0[0][c] for c in range(3)]; r0 = sum(x * x for x in u) ** 0.5; u = [x / r0 for x in u]

def frame(r):
    X = [list(x) for x in X0]
    for a in (1, 3, 4, 5):
        for c in range(3): X[a][c] += (r - r0) * u[c]
    return X

def write(fn, Xs):
    with open(fn, "w") as f:
        for X in Xs: f.write(f"{n}\n\n" + "".join(f"{s} {a:.12f} {b:.12f} {c:.12f}\n" for s, (a, b, c) in zip(SYM, X)))

def sp(X, extra):
    d = tempfile.mkdtemp(); write(f"{d}/s.xyz", [X])
    p = subprocess.run([B, "-sp", "s.xyz", *BASE, *extra, "-verbosity", "0", "-dump_gradient", "g.txt"], cwd=d, capture_output=True, text=True, timeout=600)
    txt = open(f"{d}/g.txt").read() if os.path.exists(f"{d}/g.txt") else ""
    shutil.rmtree(d, ignore_errors=True)
    if not txt: return None, None, f"FAIL rc={p.returncode}"
    G = [float(x) for x in "\n".join(l for l in txt.splitlines() if not l.startswith("#")).split()]
    return float(re.search(r"# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh", txt).group(1)), G, hashlib.md5(txt.encode()).hexdigest()

def batch(Xs, extra, carried=False):
    d = tempfile.mkdtemp(); write(f"{d}/p.xyz", Xs)
    reuse = ["-batch_reuse_topology", "true", "-gfnff.react_check_every", "1"] if carried else []
    subprocess.run([B, "-sp", "p.xyz", *BASE, *extra, *reuse, "-verbosity", "0", "-batch", "true", "-batch_out", "p.jsonl"], cwd=d, capture_output=True, text=True, timeout=1200)
    E = [None] * len(Xs)
    if os.path.exists(f"{d}/p.jsonl"):
        for line in open(f"{d}/p.jsonl"):
            r = json.loads(line); E[r["frame"]] = r.get("energy_eh")
    shutil.rmtree(d, ignore_errors=True)
    return E

# 1
h = [sp(X0, e)[2] for e in ([], OFF, ON)]
check("library geometry: absent == false == true (md5 energy + gradient)", h[0] == h[1] == h[2] and not h[0].startswith("FAIL"), " ".join(x[:12] for x in h))

# 2
rs = [round(1.80 + 0.01 * k, 2) for k in range(61)]
Eoff = batch([frame(r) for r in rs], OFF, True); Eon = batch([frame(r) for r in rs], ON, True)
Foff = batch([frame(r) for r in rs], OFF); Fon = batch([frame(r) for r in rs], ON)
if any(e is None for e in Eoff + Eon + Foff + Fon):
    check("stretch batches ran", False, f"{sum(e is None for e in Eoff + Foff)} / {sum(e is None for e in Eon + Fon)} frames without energy")
else:
    so = max(abs(Eoff[k + 1] - Eoff[k]) * K for k in range(len(rs) - 1))
    sn = max(abs(Eon[k + 1] - Eon[k]) * K for k in range(len(rs) - 1))
    check("carried, off: discrete plan change on the stretch", so > 100.0, f"largest step {so:.2f} kcal/mol")
    check("carried, on: no discrete step", sn < 10.0, f"largest step {sn:.2f} kcal/mol per 0.01 A")
    lo = [k for k, r in enumerate(rs) if r <= 1.84]; hi = [k for k, r in enumerate(rs) if r >= 2.32]
    eq = sum(Eon[k] == Eoff[k] for k in lo + hi) + sum(Fon[k] == Foff[k] for k in lo + hi)
    check("on == off below the window (s < 1) and beyond it (s >= 1.25), carried and fresh, bitwise", eq == 2 * len(lo + hi),
          f"{eq} of {2 * len(lo + hi)} frames equal")
    k2 = rs.index(2.00); k1 = rs.index(1.84)
    check("carried, on at 2.00 A between the merged and the split limit", min(Eoff[k1], Eoff[k2]) < Eon[k2] < max(Eoff[k1], Eoff[k2]),
          f"E(on, 2.00) - E(1.84) = {(Eon[k2] - Eoff[k1]) * K:+.2f}, split limit {(Eoff[k2] - Eoff[k1]) * K:+.2f} kcal/mol")

# 3
h = 1e-4
X = frame(2.00)

def fd_err(extra, verbose=False):
    d = tempfile.mkdtemp(); write(f"{d}/s.xyz", [X])
    p = subprocess.run([B, "-sp", "s.xyz", *BASE, *extra, "-verbosity", "2", "-dump_gradient", "g.txt"], cwd=d, capture_output=True, text=True, timeout=600)
    lam = [float(x) for x in re.findall(r"contact \d+-\d+: lambda = ([0-9.]+) \(1 atom pair", re.sub(r"\x1b\[[0-9;]*m", "", p.stdout))]
    txt = open(f"{d}/g.txt").read() if os.path.exists(f"{d}/g.txt") else ""
    shutil.rmtree(d, ignore_errors=True)
    if not txt: return None, lam
    G = [float(x) for x in "\n".join(l for l in txt.splitlines() if not l.startswith("#")).split()]
    Xs, idx = [], []
    for a in (0, 1):
        for c in range(3):
            for sg in (1, -1):
                Y = [list(x) for x in X]; Y[a][c] += sg * h; Xs.append(Y)
            idx.append(3 * a + c)
    E = batch(Xs, extra)
    return [G[i] - (E[2 * k] - E[2 * k + 1]) / (2 * h) for k, i in enumerate(idx)], lam

e_on, lam = fd_err(ON); e_a, _ = fd_err(ON + ["-gfnff.react_frag_heavy_split_s_max", "1000"]); e_b, _ = fd_err(OFF)
if e_on is None or e_a is None or e_b is None or len(lam) != 1:
    check("FD gate: runs and one heavy window contact", False, f"lambda {lam}")
else:
    L = lam[0]
    dev = max(abs(x - ((1 - L) * a + L * b)) for x, a, b in zip(e_on, e_a, e_b))
    print(f"INFO plain FD error at 2.00 A: on {max(map(abs, e_on)):.2e}, merged {max(map(abs, e_a)):.2e}, split (off) {max(map(abs, e_b)):.2e} Eh/A")
    check("FD linearity at r(N-C) 2.00 A (switch term exact)", dev < 1e-6 and 0.05 < L < 0.95, f"lambda {L:.4f}, max |err_on - blend of errors| {dev:.2e} Eh/A")

# 4
e4, _, tag4 = sp(X0, ON + ["-gfnff.react_frag_heavy_split_s_max", "1.0"])
check("react_frag_heavy_split_s_max 1.0 refused", e4 is None, tag4)
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
