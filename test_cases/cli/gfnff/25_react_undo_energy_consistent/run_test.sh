#!/bin/bash

# Test: react undo calls are energy consistent WITHOUT react_undo_energy_consistent since the large-systems merge (RWP-Q Q47)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 9, 2026) - AI-generated, machine-tested; human production testing pending
# docs/REV_GFNFF_Q9_UNDO_ENERGY_2026-12-09.md; rewritten Dec 19, 2026 (Q47, docs/REV_GFNFF_Q47_DEV_PARAMS_REACT_REMEASURE_2026-12-19.md):
# the Q9 defect was the stale distance read of the set-up Phase-2 solve; the Phase-2 EEQ now reads the current geometry
# (inline distances, feature/gfnff-large-systems). -gfnff.eeq_matrix_rebuild_eps_bohr 1e-300 restores the old read.
#
# Structure: OH- + 6 H2O (GMTKN55 WATER27, library id water27-ohm-h2o6), revgfnff react MD with react_frag_charge_ensemble
# and react_frag_proton_assign, 800 K csvr, dt 0.25 fs, seed 42 (formations of O-H contacts and their undo within 0.5 ps).
#   1. switch false == absent: react MD trajectory md5 equal (250 fs)
#   2. FD gate of the assembled surface in the calls that undo a formation (-gfnff.dev_react_fd_undo, h = 1e-4 A):
#      switch off (default) and switch on: every checked call max |g - g_fd| < 1e-6 Eh/A;
#      negative control, old distance read (eeq_matrix_rebuild_eps_bohr 1e-300), switch off: at least one > 1e-4 Eh/A
#   3. FD gate with a formation in flight, one call after its begin (-gfnff.dev_react_fd_any + _after_begin 1), switch on:
#      < 1e-6 Eh/A. The begin call itself is not gated (about 1e-5 Eh/A with and without the switch, TODO.md).

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 25: revgfnff react undo calls energy consistent (current-geometry Phase-2 EEQ; Q9 defect as negative control)"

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

def md(extra, maxtime, dev=None):
    d = tempfile.mkdtemp()
    shutil.copy(XYZ, os.path.join(d, "s.xyz"))
    r = subprocess.run([B, "-md", "s.xyz", *MD, "-maxtime", str(maxtime), *extra,
                        *[x for k, v in (dev or {}).items() for x in ("-gfnff." + k, v)]], cwd=d, capture_output=True, text=True,
                       timeout=600)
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

FDU = {"dev_react_fd": "6", "dev_react_fd_undo": "true", "dev_react_fd_every": "1", "dev_react_fd_h": "1e-4"}
OLD = ["-gfnff.eeq_matrix_rebuild_eps_bohr", "1e-300"]
off = md([], 500, FDU)[2]
on = md(["-gfnff.react_undo_energy_consistent", "true"], 500, FDU)[2]
old = md(OLD, 500, FDU)[2]
check("undo calls checked with the switch off (n >= 3)", len(off) >= 3, f"n = {len(off)}")
check("FD gate in the undo calls, switch off = default (max |g - g_fd| < 1e-6 Eh/A, h = 1e-4 A)",
      bool(off) and max(v for _, v in off) < 1e-6, " ".join(f"{v:.1e}" for _, v in off))
check("FD gate in the undo calls, switch on (< 1e-6 Eh/A, n >= 3)", len(on) >= 3 and max(v for _, v in on) < 1e-6,
      " ".join(f"{v:.1e}" for _, v in on))
check("negative control: old distance read (eps 1e-300), switch off shows the Q9 defect (some > 1e-4 Eh/A)",
      bool(old) and max(v for _, v in old) > 1e-4, " ".join(f"{v:.1e}" for _, v in old))
FDB = {"dev_react_fd": "4", "dev_react_fd_any": "true", "dev_react_fd_after_begin": "1", "dev_react_fd_every": "1",
       "dev_react_fd_h": "1e-4"}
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
