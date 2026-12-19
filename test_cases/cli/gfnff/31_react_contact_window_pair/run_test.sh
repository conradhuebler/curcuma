#!/bin/bash

# Test: react_contact_window_pair, one react contact window per element pair (RWP8 Q12)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 18, 2026) - AI-generated, machine-tested; human production testing pending
# docs/REV_GFNFF_Q12_PAIR_CONTACT_WINDOW_2026-12-18.md
#
# Structure: Cl- + H2O (GMTKN55 AHB21/5, library id ahb21-chloride-water). The H-bonded H is moved along the Cl...H line
# from 2.45 A to 1.255 A in 0.005 A steps (geometries made here from the library structure), carried react topology
# (-batch_reuse_topology, react scan every call), -gfnff.dev_react_eventlog true.
#   1. switch false == absent: md5 of the batch energies and the event lines equal
#   2. switch off: the first Cl-H begin_form at r/thr in (1.55, 1.6115] (entry 1.611x of the plain threshold)
#   3. switch on: the first Cl-H begin_form at r/thr in (1.30, 1.3425] (1.611 x 0.833), and the Cl-H formation completes
#      (complete_form_kept) on the path (window end 1.189 x 0.833 thr = 1.334 A, path ends at 1.255 A)
#   4. switch on, react MD (300 K, 40 fs) from the path frame at r(Cl-H) = 1.75 A with -gfnff.dev_react_fd_any: FD gate of the
#      assembled surface with the Cl-H formation in flight on the scaled coordinate < 1e-6 Eh/A (h = 1e-4 A, n >= 1)
#   5. switch on together with react_hbond_window_scale 0.78: error exit

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 31: revgfnff react_contact_window_pair (per-element-pair react window)"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import hashlib, os, re, shutil, subprocess, sys, tempfile
import numpy as np
B = os.environ["CURCUMA"]
L = open("ahb21-chloride-water.xyz").read().split("\n")
sym = [l.split()[0] for l in L[2:6]]
x = np.array([[float(v) for v in l.split()[1:4]] for l in L[2:6]])
h = min((2, 3), key=lambda k: np.linalg.norm(x[k] - x[0]))
u = (x[h] - x[0]) / np.linalg.norm(x[h] - x[0])
frames = []
for d in np.arange(2.45, 1.2525, -0.005):
    y = x.copy(); y[h] = x[0] + u * d; frames.append((d, y))
def xyz(y):
    return "4\n\n" + "".join(f"{s} {a:.8f} {b:.8f} {c:.8f}\n" for s, (a, b, c) in zip(sym, y))
REACT = ["-method", "revgfnff", "-gfnff.topology_mode", "react", "-gfnff.react_frag_charge_ensemble", "true",
         "-gfnff.react_frag_proton_assign", "true", "-gfnff.cache_topology", "false", "-charge", "-1", "-threads", "1", "-no_bmt"]
EV = re.compile(r"^REACT_EV (\S+) (\d+) (\d+) (\d+) (\d+) (\S+) (\S+)")
fails = 0

def check(name, ok, detail):
    global fails
    print(("PASS " if ok else "FAIL ") + name + ": " + detail)
    if not ok:
        fails += 1

def path(extra):
    d = tempfile.mkdtemp()
    open(f"{d}/p.xyz", "w").write("".join(xyz(y) for _, y in frames))
    p = subprocess.run([B, "-sp", "p.xyz", *REACT, "-gfnff.react_check_every", "1", "-batch", "true", "-batch_reuse_topology", "true",
                        "-batch_out", "p.jsonl", "-verbosity", "0", *extra, "-gfnff.dev_react_eventlog", "true"], cwd=d, capture_output=True,
                       text=True, timeout=600)
    jl = open(f"{d}/p.jsonl").read() if os.path.exists(f"{d}/p.jsonl") else ""
    ev = [l for l in p.stdout.splitlines() if l.startswith("REACT_EV ")]
    shutil.rmtree(d, ignore_errors=True)
    key = hashlib.md5((jl + "\n".join(re.sub(r" (M|V0x[0-9a-f]+)$", "", l) for l in ev)).encode()).hexdigest()
    clh = [EV.match(l).groups() for l in ev if EV.match(l) and {EV.match(l).group(4), EV.match(l).group(5)} == {"17", "1"}]
    return p.returncode, key, clh

a = path([]); f = path(["-gfnff.react_contact_window_pair", "false"]); o = path(["-gfnff.react_contact_window_pair", "true"])
check("switch false == absent (batch energies + event lines md5)", a[0] == 0 and a[1] == f[1], f"{a[1][:12]} vs {f[1][:12]}")
b_off = [float(g[5]) for g in a[2] if g[0] == "begin_form"]
b_on = [float(g[5]) for g in o[2] if g[0] == "begin_form"]
check("switch off: first Cl-H begin at r/thr in (1.55, 1.6115]", bool(b_off) and 1.55 < b_off[0] <= 1.6115, f"{b_off[:3]}")
check("switch on: first Cl-H begin at r/thr in (1.30, 1.3425]", o[0] == 0 and bool(b_on) and 1.30 < b_on[0] <= 1.3425, f"{b_on[:3]}")
check("switch on: the Cl-H formation completes on the path", any(g[0] == "complete_form_kept" for g in o[2]),
      f"{sum(1 for g in o[2] if g[0] == 'complete_form_kept')} complete events")

y175 = min(frames, key=lambda t: abs(t[0] - 1.75))[1]
d = tempfile.mkdtemp(); open(f"{d}/s.xyz", "w").write(xyz(y175))
FD = {"dev_react_fd": "6", "dev_react_fd_any": "true", "dev_react_fd_after_begin": "4", "dev_react_fd_every": "1",
      "dev_react_fd_h": "1e-4"}
p = subprocess.run([B, "-md", "s.xyz", *REACT, "-gfnff.disp_c6_fused", "false", "-temperature", "300", "-maxtime", "40",
                    "-md.time_step", "0.25", "-md.thermostat", "csvr", "-md.coupling", "10", "-seed", "42", "-md.rev_dt_cap", "0",
                    "-md.no_restart", "-verbosity", "1", "-gfnff.react_contact_window_pair", "true",
                    *[x for k, v in FD.items() for x in ("-gfnff." + k, v)]], cwd=d, capture_output=True, text=True, timeout=600)
shutil.rmtree(d, ignore_errors=True)
out = re.sub(r"\x1b\[[0-9;]*m", "", p.stdout)
fd = [float(m.group(1)) for m in re.finditer(r"REACT_FD call \d+ h \S+ A max\|FD-ana\| (\S+) Eh/A.*\[1-[0-9]+ form tight", out)]
fd_all = [float(m.group(1)) for m in re.finditer(r"REACT_FD call \d+ h \S+ A max\|FD-ana\| (\S+) Eh/A", out)]
check("FD gate with the Cl-H formation in flight, switch on (< 1e-6 Eh/A, n >= 1)", p.returncode == 0 and len(fd) >= 1 and max(fd_all) < 1e-6,
      f"Cl-H in flight n = {len(fd)}, all checks " + " ".join(f"{v:.1e}" for v in fd_all))

d = tempfile.mkdtemp(); open(f"{d}/s.xyz", "w").write(xyz(x))
p = subprocess.run([B, "-sp", "s.xyz", *REACT, "-gfnff.react_contact_window_pair", "true", "-gfnff.react_hbond_window_scale", "0.78"],
                   cwd=d, capture_output=True, text=True, timeout=120)
shutil.rmtree(d, ignore_errors=True)
check("combination with react_hbond_window_scale 0.78 is an error", p.returncode != 0 and "cannot be combined" in p.stdout + p.stderr,
      f"rc {p.returncode}")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
