#!/bin/bash

# Test: react_corner_consistent, stored react corners stay the state of their own topology (RWP8 Q10)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 16, 2026) - AI-generated, machine-tested; human production testing pending
# docs/REV_GFNFF_Q10_UNDO_IN_PLACE_2026-12-16.md
#
# Structure: OH- + 6 H2O (GMTKN55 WATER27, library id water27-ohm-h2o6), revgfnff react MD with react_frag_charge_ensemble
# and react_frag_proton_assign, 800 K csvr, dt 0.25 fs, seed 42 (formations of O-H contacts and their undo within 0.5 ps).
#   1. switch false == absent: react MD trajectory md5 equal (250 fs)
#   2. -gfnff.dev_react_q10 decomposition of every undo, switch on: no returned corner carries a fading-well copy of the
#      undone pair, and re-detecting its HB/XB lists at the undo changes nothing (|d_hb| < 1e-6 kcal/mol, n >= 3 undos)
#   3. FD gate of the assembled surface in the undo calls (-gfnff.dev_react_fd_undo, h = 1e-4 A), switch on together with
#      react_undo_energy_consistent: < 1e-6 Eh/A
#   4. FD gate with a formation in flight (-gfnff.dev_react_fd_any, 4 calls after a begin, across the corner HB refresh),
#      switch on: < 1e-6 Eh/A

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 30: revgfnff react_corner_consistent (stored corners keep their own wells and HB lists)"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import hashlib, os, re, subprocess, sys, tempfile, shutil
B = os.environ["CURCUMA"]
XYZ = os.path.abspath("water27-ohm-h2o6.xyz")
MD = ["-method", "revgfnff", "-gfnff.topology_mode", "react", "-gfnff.react_frag_charge_ensemble", "true",
      "-gfnff.react_frag_proton_assign", "true", "-gfnff.cache_topology", "false", "-gfnff.disp_c6_fused", "false",
      "-charge", "-1", "-temperature", "800", "-md.time_step", "0.25", "-md.thermostat", "csvr", "-md.coupling", "10",
      "-seed", "42", "-threads", "1", "-no_bmt", "-md.rev_dt_cap", "0", "-md.no_restart", "-verbosity", "1"]
FDRE = re.compile(r"REACT_FD call (\d+) h \S+ A max\|FD-ana\| (\S+) Eh/A")
ON = ["-gfnff.react_corner_consistent", "true"]
fails = 0

def md(extra, maxtime, dev=None):
    d = tempfile.mkdtemp()
    shutil.copy(XYZ, os.path.join(d, "s.xyz"))
    r = subprocess.run([B, "-md", "s.xyz", *MD, "-maxtime", str(maxtime), *extra,
                        *[x for k, v in (dev or {}).items() for x in ("-gfnff." + k, v)]], cwd=d, capture_output=True, text=True,
                       timeout=600)
    trj = [os.path.join(a, f) for a, _, fs in os.walk(d) for f in fs if f.endswith(".trj.xyz")]
    h = hashlib.md5(re.sub(rb"\*\* Curcuma [^\n]*", b"", open(trj[0], "rb").read())).hexdigest() if trj else None
    out = re.sub(r"\x1b\[[0-9;]*m", "", r.stdout)
    fd = [(int(m.group(1)), float(m.group(2))) for m in FDRE.finditer(out)]
    q10 = []
    for l in out.splitlines():
        l = re.sub(r"^\[[A-Z]+\]\s*", "", l)
        if l.startswith("Q10UNDO "):
            p = l.split()
            q10.append({k: float(v) for k, v in zip(p[3::2], p[4::2])})
    shutil.rmtree(d, ignore_errors=True)
    return r.returncode, h, fd, q10

def check(name, ok, detail):
    global fails
    print(("PASS " if ok else "FAIL ") + name + ": " + detail)
    if not ok:
        fails += 1

r0 = md([], 250); r1 = md(["-gfnff.react_corner_consistent", "false"], 250)
check("switch false == absent (react MD trajectory md5, 250 fs)", r0[0] == 0 and r0[1] is not None and r0[1] == r1[1], f"{r0[1]} vs {r1[1]}")

q = md(ON, 500, {"dev_react_q10": "true"})[3]
check("undos decomposed with the switch on (n >= 3)", len(q) >= 3, f"n = {len(q)}")
check("no fading-well copy of the undone pair in the returned corner", bool(q) and all(u["has_copy"] == 0 for u in q),
      f"{sum(1 for u in q if u['has_copy'] > 0)} of {len(q)}")
check("returned corner's HB/XB lists current at the undo (|d_hb| < 1e-6 kcal/mol)", bool(q) and max(abs(u["hb"]) for u in q) < 1e-6,
      f"max {max((abs(u['hb']) for u in q), default=float('nan')):.2e}")

FDU = {"dev_react_fd": "6", "dev_react_fd_undo": "true", "dev_react_fd_every": "1", "dev_react_fd_h": "1e-4"}
on = md(ON + ["-gfnff.react_undo_energy_consistent", "true"], 500, FDU)[2]
check("undo calls checked (n >= 3)", len(on) >= 3, f"n = {len(on)}")
check("FD gate in the undo calls, both switches on (< 1e-6 Eh/A, h = 1e-4 A)", bool(on) and max(v for _, v in on) < 1e-6,
      " ".join(f"{v:.1e}" for _, v in on))
FDB = {"dev_react_fd": "6", "dev_react_fd_any": "true", "dev_react_fd_after_begin": "4", "dev_react_fd_every": "1",
       "dev_react_fd_h": "1e-4"}
fl = md(ON, 500, FDB)[2]
check("FD gate with a formation in flight (4 calls after a begin), switch on (< 1e-6 Eh/A, n >= 3)",
      len(fl) >= 3 and max(v for _, v in fl) < 1e-6, " ".join(f"{v:.1e}" for _, v in fl))
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
