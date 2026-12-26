#!/usr/bin/env python3
"""NPT smoke test of the periodic native QM (QM_PERIODIC V1): -md with -barostat berendsen and a cell.

Runs 2 fs (dt 0.5 fs, pcoupl_interval 1) of water in the 8 A cell with --method, checks exit 0, that the status table
carries a pressure and that the cell volume changed. Not a physics test (2 fs, one molecule).
Claude Generated (Nov 2026). Plain python3.
"""
import argparse, json, os, re, subprocess, sys, tempfile

ap = argparse.ArgumentParser()
ap.add_argument("--curcuma", required=True)
ap.add_argument("--ref", required=True)
ap.add_argument("--method", default="hf")
ap.add_argument("--barostat", default="berendsen")
a = ap.parse_args()
geo = json.load(open(a.ref))["water_c8"]
tmp = tempfile.mkdtemp(prefix="qm_pbc_npt_")
xyz = os.path.join(tmp, "w.xyz")
with open(xyz, "w") as f:
    f.write("%d\nunitcell %.6f %.6f %.6f\n" % (len(geo["atoms"]), *geo["edges"]))
    for s, x in geo["atoms"]:
        f.write("%s %.8f %.8f %.8f\n" % (s, *x))
cmd = [a.curcuma, "-md", xyz, "-method", a.method, "-barostat", a.barostat, "-tau_p", "20", "-pcoupl_interval", "1",
       "-md.max_time", "2", "-time_step", "0.5", "-print_frequency", "0", "-no_bmt", "-threads", "4", "-verbosity", "1"]
out = subprocess.run(cmd, capture_output=True, text=True, timeout=3000, cwd=tmp)
txt = re.sub(r"\x1b\[[0-9;]*m", "", out.stdout + out.stderr)
rows = [l.split() for l in txt.splitlines() if re.match(r"^ +[0-9]+\.[0-9]+ +-[0-9]", l)]
vols = sorted(set(r[17] for r in rows if len(r) >= 20))
print("exit %d, %d status rows, volumes %s, pressures %s" % (out.returncode, len(rows), vols, [r[15] for r in rows][:5]))
ok = out.returncode == 0 and len(rows) >= 3 and len(vols) >= 2
if not ok:
    print(txt[-3000:])
sys.exit(0 if ok else 1)
