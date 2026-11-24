#!/bin/bash

# Test: react_frag_charge_ensemble variant cap and guard (react_frag_max_variants, react_frag_variant_limit)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 24, 2026) - AI-generated, machine-tested; human production testing pending
# docs/REV_GFNFF_REACT_FRAG_ENSEMBLE.md, section "Memory"
#
# Probe: Cl2- (two charge variants of equal weight, both in use every step).
#   1. -sp: switches absent == react_frag_max_variants 1 == react_frag_variant_limit 2 (bitwise; an in-use variant is
#      never released, the guard is not reached)
#   2. -sp: react_frag_variant_limit 1 stops with an ERROR naming react_frag_variant_limit (2 variants held > 1)
#   3. -md (20 steps): react_frag_max_variants 1 == switches absent (status lines bitwise, minus the wall-time column);
#      react_frag_variant_limit 1 ends the run with the ERROR line at the first step

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 18: react_frag_charge_ensemble variant cap and guard"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import os, re, subprocess, sys, tempfile, shutil
B = os.environ["CURCUMA"]
XYZ = os.path.abspath("cl2-anion.xyz")
ENS = ["-gfnff.topology_mode", "react", "-gfnff.react_frag_charge_ensemble", "true"]
ANSI = re.compile(r"\x1b\[[0-9;]*m")
STATUS = re.compile(r"^\s*(-?\d+\.\d+|-?nan|nan)(\s+(-?\d+\.\d+|-?nan|nan|-?inf)){13,}", re.I)
fails = 0

def run(cmd_tail, md=False):
    d = tempfile.mkdtemp()
    shutil.copy(XYZ, os.path.join(d, "s.xyz"))
    if md:
        cmd = [B, "-md", "s.xyz", "-method", "revgfnff", "-charge", "-1", "-gfnff.cache_topology", "false", "-threads", "1", "-no_bmt",
               "-verbosity", "1", "-md.time_step", "0.5", "-maxtime", "10", "-temperature", "300", "-md.seed", "42",
               "-md.no_restart", "-md.print_frequency", "0.5", "-md.thermostat", "csvr", "-md.rev_dt_cap", "0"] + cmd_tail
    else:
        cmd = [B, "-sp", "s.xyz", "-method", "revgfnff", "-charge", "-1", "-gfnff.cache_topology", "false", "-threads", "1", "-no_bmt",
               "-verbosity", "1", "-dump_gradient", "g.txt"] + cmd_tail
    r = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=300)
    g = open(os.path.join(d, "g.txt")).read() if os.path.exists(os.path.join(d, "g.txt")) else None
    shutil.rmtree(d, ignore_errors=True)
    out = ANSI.sub("", r.stdout + r.stderr)
    status = [" ".join(l.split()[:-2]) for l in out.splitlines() if STATUS.match(l)]
    return r.returncode, g, out, status

def check(name, ok, detail=""):
    global fails
    print(("PASS " if ok else "FAIL ") + name + (": " + detail if detail else ""))
    if not ok:
        fails += 1

rc0, g0, out0, _ = run(ENS)
rc1, g1, _, _ = run(ENS + ["-gfnff.react_frag_max_variants", "1"])
rc2, g2, _, _ = run(ENS + ["-gfnff.react_frag_variant_limit", "2"])
check("sp default ran", rc0 == 0 and g0 is not None, f"rc {rc0}")
check("sp cap 1 == default (bitwise)", g1 is not None and g1 == g0)
check("sp limit 2 == default (bitwise)", g2 is not None and g2 == g0)
rc3, g3, out3, _ = run(ENS + ["-gfnff.react_frag_variant_limit", "1"])
check("sp limit 1 stops with the guard error", "react_frag_variant_limit = 1" in out3 and "ERROR" in out3, f"rc {rc3}")

_, _, _, s0 = run(ENS, md=True)
_, _, _, s1 = run(ENS + ["-gfnff.react_frag_max_variants", "1"], md=True)
check("md default produced status lines", len(s0) >= 10, f"{len(s0)} lines")
check("md cap 1 == default (status lines bitwise)", s0 == s1, f"{len(s0)} vs {len(s1)} lines")
_, _, out4, s4 = run(ENS + ["-gfnff.react_frag_variant_limit", "1"], md=True)
check("md limit 1 stops with the guard error", "react_frag_variant_limit = 1" in out4 and len(s4) < len(s0), f"{len(s4)} status lines")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
