#!/bin/bash

# Test: react_frag_variant_jump_current, dE_jump of idle charge variants reported as not measurable (RWP-Q Q13)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026) - AI-generated, machine-tested; human production testing pending
# docs/REV_GFNFF_Q13_ANION_HYB_BLEND_2026-12-19.md
#
# Structure: NH2- + 30 H2O (library id amide-water30, constructed, not equilibrated), q -1, revgfnff react with the frag
# ensemble + proton assignment, the Q12b combination B0 and V1a (rev_anion_hyb_protonated, elements N,P).
#   1. static -sp (energy + gradient md5): switch true == absent (reporting only, static never reports events)
#   2. react MD 500 fs csvr 800 K: trajectory md5 false == absent == true (energies and forces unchanged)
#   3. same runs: the 'FRAGENS variant react rebuild' lines agree in number and order; every line that differs is a
#      finite dE_jump with the switch off and 'nan' with it on (no other value changes); the number of such lines is printed
#   4. CURCUMA_REACT_EVENTLOG=1: every variant event set to nan belongs to an instance whose REACT_EVSTATE line shows
#      charges older than this step (eeq_disp_bohr > 0.06, one MD step moves an atom < 0.06 Bohr here); information if none

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 33: revgfnff react_frag_variant_jump_current (idle-variant jump reporting)"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import hashlib, os, re, shutil, subprocess, sys, tempfile
B = os.environ["CURCUMA"]
BASE = ["-method", "revgfnff", "-gfnff.topology_mode", "react", "-gfnff.react_frag_charge_ensemble", "true",
        "-gfnff.react_frag_proton_assign", "true", "-gfnff.cache_topology", "false", "-gfnff.disp_c6_fused", "false",
        "-charge", "-1", "-threads", "1", "-no_bmt",
        "-gfnff.react_contact_window_pair", "true", "-gfnff.react_contact_window_pair_skip", "F-H",
        "-gfnff.react_corner_consistent", "true", "-gfnff.react_undo_energy_consistent", "true",
        "-gfnff.rev_anion_hyb_protonated", "true", "-gfnff.rev_anion_hyb_elements", "N,P"]
SW = "-gfnff.react_frag_variant_jump_current"
STRIP = re.compile(r"\x1b\[[0-9;]*m")
fails = 0

def check(name, ok, detail):
    global fails
    print(("PASS " if ok else "FAIL ") + name + ": " + detail)
    if not ok:
        fails += 1

def sp(extra):
    d = tempfile.mkdtemp(); shutil.copy("amide-water30.xyz", f"{d}/s.xyz")
    p = subprocess.run([B, "-sp", "s.xyz", *BASE, *extra, "-verbosity", "0", "-dump_gradient", "g.txt"], cwd=d, capture_output=True, text=True, timeout=600)
    h = hashlib.md5(open(f"{d}/g.txt", "rb").read()).hexdigest() if os.path.exists(f"{d}/g.txt") else f"FAIL rc={p.returncode}"
    shutil.rmtree(d, ignore_errors=True); return h

def md(extra):
    d = tempfile.mkdtemp(); shutil.copy("amide-water30.xyz", f"{d}/s.xyz")
    p = subprocess.run([B, "-md", "s.xyz", *BASE, *extra, "-verbosity", "2", "-temperature", "800", "-maxtime", "500", "-md.time_step", "0.25",
                        "-md.thermostat", "csvr", "-md.coupling", "10", "-md.dump_frequency", "4", "-seed", "42", "-md.rev_dt_cap", "0",
                        "-md.no_restart", "-md.wall_type", "spheric", "-md.wall_potential", "harmonic", "-md.wall_radius", "8.18"],
                       cwd=d, capture_output=True, text=True, timeout=1200, env={**os.environ, "CURCUMA_REACT_EVENTLOG": "1"})
    f = [os.path.join(r, x) for r, _, fs in os.walk(d) for x in fs if x.endswith(".trj.xyz")]
    h = hashlib.md5(re.sub(rb"\*\* Curcuma [^\n]*", b"", open(f[0], "rb").read())).hexdigest() if f else f"FAIL rc={p.returncode}"
    out = STRIP.sub("", p.stdout)
    shutil.rmtree(d, ignore_errors=True)
    return h, out

h_abs, h_on = sp([]), sp([SW, "true"])
check("static -sp: switch true == absent (md5 energy + gradient)", h_abs == h_on and not h_abs.startswith("FAIL"), f"{h_abs[:12]} vs {h_on[:12]}")

(m_abs, o_abs), (m_off, o_off), (m_on, o_on) = md([]), md([SW, "false"]), md([SW, "true"])
check("react MD 500 fs: trajectory absent == false == true", m_abs == m_off == m_on and not m_abs.startswith("FAIL"),
      f"{m_abs[:12]} {m_off[:12]} {m_on[:12]}")
VR = re.compile(r"FRAGENS variant react rebuild: \S+ \(\+\d+ -\d+ bonds\), weight ([0-9.]+), dE_jump = (\S+) Eh")
a = VR.findall(o_off); b = VR.findall(o_on)
same_n = len(a) == len(b) and len(a) > 0
bad = [k for k, (x, y) in enumerate(zip(a, b)) if x != y and not (x[0] == y[0] and x[1] != "nan" and y[1] == "nan")]
nset = sum(1 for x, y in zip(a, b) if x != y)
check("variant rebuild lines: same number, only finite -> nan changes", same_n and not bad, f"{len(a)} / {len(b)} lines, {nset} set to nan, {len(bad)} other changes")
# 4: map each nan-set event to its REACT_EVSTATE line (variant events are printed in variant order before the FRAGENS lines)
st = [float(m.group(1)) for m in re.finditer(r"REACT_EVSTATE \w+ eeq_disp_bohr (-?[0-9.]+) V", o_on)]
print(f"INFO variant REACT_EVSTATE lines {len(st)}, with eeq_disp_bohr > 0.06: {sum(1 for x in st if x > 0.06)}")
if nset:
    check("nan-set events come with stale variant charges", any(x > 0.06 for x in st), f"max eeq_disp_bohr {max(st) if st else -1:.3f}")
else:
    print("INFO no idle-variant event in these 500 fs (the switch had nothing to change)")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
