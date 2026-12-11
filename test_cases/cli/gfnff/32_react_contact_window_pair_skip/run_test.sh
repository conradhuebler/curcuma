#!/bin/bash

# Test: react_contact_window_pair_skip, table pairs kept at the plain react window (RWP8 Q12b)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026) - AI-generated, machine-tested; human production testing pending
# docs/REV_GFNFF_Q12_PAIR_CONTACT_WINDOW_2026-12-18.md section Q12b
#
# Structures: Cl- + H2O and F- + H2O (GMTKN55 AHB21/5 and AHB21/2, library ids ahb21-chloride-water,
# ahb21-fluoride-water). The H-bonded H is moved along the X...H line (Cl: 2.45 -> 1.255 A, F: 2.00 -> 0.95 A, 0.005 A
# steps; geometries made here), carried react topology (-batch_reuse_topology, react scan every call),
# CURCUMA_REACT_EVENTLOG=1; key = md5 of the batch energies and the event lines.
#   1. pair true: skip absent == skip '' (Cl and F path)
#   2. F path: pair true + skip F-H == pair false (F, O, H: F-H is the only table pair in the system)
#   3. Cl path: pair true + skip F-H == pair true (no F in the system)
#   4. F path: first F-H begin_form at r/thr in (1.30, 1.3295] with pair true (1.611 x 0.825), in (1.55, 1.6115] with skip
#   5. skip 'H-F' == skip 'F-H'; skip 'C-H' and skip 'Cl-N' (not in the table) are an error exit
#   6. skip 'C-H' with a static -sp (no react) is an error exit too (validated at set-up)

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 32: revgfnff react_contact_window_pair_skip (pair window exemptions)"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import hashlib, os, re, shutil, subprocess, sys, tempfile
import numpy as np
B = os.environ["CURCUMA"]
REACT = ["-method", "revgfnff", "-gfnff.topology_mode", "react", "-gfnff.react_frag_charge_ensemble", "true",
         "-gfnff.react_frag_proton_assign", "true", "-gfnff.cache_topology", "false", "-charge", "-1", "-threads", "1", "-no_bmt"]
EV = re.compile(r"^REACT_EV (\S+) (\d+) (\d+) (\d+) (\d+) (\S+) (\S+)")
PW = ["-gfnff.react_contact_window_pair", "true"]
SK = "-gfnff.react_contact_window_pair_skip"
fails = 0

def check(name, ok, detail):
    global fails
    print(("PASS " if ok else "FAIL ") + name + ": " + detail)
    if not ok:
        fails += 1

def load(fn):
    L = open(fn).read().split("\n")
    return [l.split()[0] for l in L[2:6]], np.array([[float(v) for v in l.split()[1:4]] for l in L[2:6]])

def frames(fn, d0, d1):
    sym, x = load(fn)
    h = min((2, 3), key=lambda k: np.linalg.norm(x[k] - x[0]))
    u = (x[h] - x[0]) / np.linalg.norm(x[h] - x[0])
    out = []
    for d in np.arange(d0, d1 - 0.0025, -0.005):
        y = x.copy(); y[h] = x[0] + u * d; out.append(y)
    return sym, x, out

def xyz(sym, y):
    return "4\n\n" + "".join(f"{s} {a:.8f} {b:.8f} {c:.8f}\n" for s, (a, b, c) in zip(sym, y))

def path(sym, fr, extra, zx):
    d = tempfile.mkdtemp()
    open(f"{d}/p.xyz", "w").write("".join(xyz(sym, y) for y in fr))
    p = subprocess.run([B, "-sp", "p.xyz", *REACT, "-gfnff.react_check_every", "1", "-batch", "true", "-batch_reuse_topology", "true",
                        "-batch_out", "p.jsonl", "-verbosity", "0", *extra], cwd=d, capture_output=True, text=True, timeout=600,
                       env={**os.environ, "CURCUMA_REACT_EVENTLOG": "1"})
    jl = open(f"{d}/p.jsonl").read() if os.path.exists(f"{d}/p.jsonl") else ""
    ev = [l for l in p.stdout.splitlines() if l.startswith("REACT_EV ")]
    shutil.rmtree(d, ignore_errors=True)
    key = hashlib.md5((jl + "\n".join(re.sub(r" (M|V0x[0-9a-f]+)$", "", l) for l in ev)).encode()).hexdigest()
    xh = [EV.match(l).groups() for l in ev if EV.match(l) and {EV.match(l).group(4), EV.match(l).group(5)} == {zx, "1"}]
    first = [float(g[5]) for g in xh if g[0] == "begin_form"]
    return p.returncode, key, first, len(jl.splitlines())

cs, cx, cf = frames("ahb21-chloride-water.xyz", 2.45, 1.255)
fs, fx, ff = frames("ahb21-fluoride-water.xyz", 2.00, 0.95)
c_on, c_empty, c_skf = path(cs, cf, PW, "17"), path(cs, cf, PW + [SK, ""], "17"), path(cs, cf, PW + [SK, "F-H"], "17")
f_on, f_empty, f_skf = path(fs, ff, PW, "9"), path(fs, ff, PW + [SK, ""], "9"), path(fs, ff, PW + [SK, "F-H"], "9")
f_off, f_hf = path(fs, ff, [], "9"), path(fs, ff, PW + [SK, "H-F"], "9")
ok_rc = all(r[0] == 0 and r[3] == n for r, n in ((c_on, len(cf)), (c_empty, len(cf)), (c_skf, len(cf)), (f_on, len(ff)),
                                                   (f_empty, len(ff)), (f_skf, len(ff)), (f_off, len(ff)), (f_hf, len(ff))))
check("all paths run to the end", ok_rc, f"{len(cf)} Cl frames, {len(ff)} F frames")
check("pair true: skip absent == skip '' (Cl path)", c_on[1] == c_empty[1], f"{c_on[1][:12]} vs {c_empty[1][:12]}")
check("pair true: skip absent == skip '' (F path)", f_on[1] == f_empty[1], f"{f_on[1][:12]} vs {f_empty[1][:12]}")
check("F path: pair true + skip F-H == pair false", f_skf[1] == f_off[1], f"{f_skf[1][:12]} vs {f_off[1][:12]}")
check("F path: pair true + skip F-H differs from pair true", f_skf[1] != f_on[1], f"{f_skf[1][:12]} vs {f_on[1][:12]}")
check("Cl path: pair true + skip F-H == pair true", c_skf[1] == c_on[1], f"{c_skf[1][:12]} vs {c_on[1][:12]}")
check("F path, pair true: first F-H begin at r/thr in (1.30, 1.3295]", bool(f_on[2]) and 1.30 < f_on[2][0] <= 1.3295, f"{f_on[2][:3]}")
check("F path, skip F-H: first F-H begin at r/thr in (1.55, 1.6115]", bool(f_skf[2]) and 1.55 < f_skf[2][0] <= 1.6115, f"{f_skf[2][:3]}")
check("skip 'H-F' == skip 'F-H'", f_hf[1] == f_skf[1], f"{f_hf[1][:12]} vs {f_skf[1][:12]}")

def err(extra, react=True):
    d = tempfile.mkdtemp(); open(f"{d}/s.xyz", "w").write(xyz(fs, fx))
    args = REACT if react else ["-method", "revgfnff", "-charge", "-1", "-threads", "1", "-no_bmt", "-gfnff.cache_topology", "false"]
    p = subprocess.run([B, "-sp", "s.xyz", *args, *PW, *extra], cwd=d, capture_output=True, text=True, timeout=120)
    shutil.rmtree(d, ignore_errors=True)
    return p.returncode != 0 and "react_contact_window_pair_skip: unknown pair" in p.stdout + p.stderr, p.returncode

for v in ("C-H", "Cl-N"):
    e = err([SK, v]); check(f"skip '{v}' is an error (react)", e[0], f"rc {e[1]}")
e = err([SK, "C-H"], react=False); check("skip 'C-H' is an error (static -sp)", e[0], f"rc {e[1]}")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
