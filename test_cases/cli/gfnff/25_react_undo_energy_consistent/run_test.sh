#!/bin/bash

# Test: react_undo_energy_consistent, the call that regenerates the react slot solves its own Phase-2 charges (RWP8 Q9)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 9, 2026) - AI-generated, machine-tested; human production testing pending
# docs/REV_GFNFF_Q9_UNDO_ENERGY_2026-12-09.md
#
# Structure: OH- + 6 H2O (GMTKN55 WATER27, library id water27-ohm-h2o6), revgfnff react MD with react_frag_charge_ensemble
# and react_frag_proton_assign, 800 K csvr, dt 0.25 fs, seed 42 (formations of O-H contacts and their undo within 0.5 ps).
#   1. switch false == absent: react MD trajectory md5 equal (250 fs)
#   2. FD gate of the assembled surface in the calls that undo a formation (CURCUMA_REACT_FD_UNDO, h = 1e-4 A):
#      switch on: every checked call max |g - g_fd| < 1e-6 Eh/A; switch off: at least one > 1e-4 Eh/A (the defect)
#   3. FD gate with a formation in flight, one call after its begin (CURCUMA_REACT_FD_ANY + _AFTER_BEGIN 1), switch on:
#      < 1e-6 Eh/A. The begin call itself is not gated (about 1e-5 Eh/A with and without the switch, TODO.md).

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 25: revgfnff react_undo_energy_consistent (own Phase-2 solve after a slot regeneration)"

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
fails = 0

def md(extra, maxtime, env=None):
    d = tempfile.mkdtemp()
    shutil.copy(XYZ, os.path.join(d, "s.xyz"))
    r = subprocess.run([B, "-md", "s.xyz", *MD, "-maxtime", str(maxtime), *extra], cwd=d, capture_output=True, text=True,
                       timeout=600, env={**os.environ, **(env or {})})
    trj = [os.path.join(a, f) for a, _, fs in os.walk(d) for f in fs if f.endswith(".trj.xyz")]
    h = hashlib.md5(re.sub(rb"\*\* Curcuma [^\n]*", b"", open(trj[0], "rb").read())).hexdigest() if trj else None
    fd = [(int(m.group(1)), float(m.group(2))) for m in FDRE.finditer(re.sub(r"\x1b\[[0-9;]*m", "", r.stdout))]
    shutil.rmtree(d, ignore_errors=True)
    return r.returncode, h, fd

def check(name, ok, detail):
    global fails
    print(("PASS " if ok else "FAIL ") + name + ": " + detail)
    if not ok:
        fails += 1

r0 = md([], 250); r1 = md(["-gfnff.react_undo_energy_consistent", "false"], 250)
check("switch false == absent (react MD trajectory md5, 250 fs)", r0[0] == 0 and r0[1] is not None and r0[1] == r1[1], f"{r0[1]} vs {r1[1]}")

FDU = {"CURCUMA_REACT_FD": "6", "CURCUMA_REACT_FD_UNDO": "1", "CURCUMA_REACT_FD_EVERY": "1", "CURCUMA_REACT_FD_H": "1e-4"}
on = md(["-gfnff.react_undo_energy_consistent", "true"], 500, FDU)[2]
off = md([], 500, FDU)[2]
check("undo calls checked with the switch on (n >= 3)", len(on) >= 3, f"n = {len(on)}")
check("FD gate in the undo calls, switch on (max |g - g_fd| < 1e-6 Eh/A, h = 1e-4 A)", bool(on) and max(v for _, v in on) < 1e-6,
      " ".join(f"{v:.1e}" for _, v in on))
check("FD gate in the undo calls, switch off shows the defect (some > 1e-4 Eh/A)", bool(off) and max(v for _, v in off) > 1e-4,
      " ".join(f"{v:.1e}" for _, v in off))
FDB = {"CURCUMA_REACT_FD": "4", "CURCUMA_REACT_FD_ANY": "1", "CURCUMA_REACT_FD_AFTER_BEGIN": "1", "CURCUMA_REACT_FD_EVERY": "1",
       "CURCUMA_REACT_FD_H": "1e-4"}
fl = md(["-gfnff.react_undo_energy_consistent", "true"], 500, FDB)[2]
check("FD gate with a formation in flight (call after its begin), switch on (< 1e-6 Eh/A, n >= 2)",
      len(fl) >= 2 and max(v for _, v in fl) < 1e-6, " ".join(f"{v:.1e}" for _, v in fl))
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
