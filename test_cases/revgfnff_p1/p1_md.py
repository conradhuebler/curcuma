#!/usr/bin/env python3
"""P1 MD parity (Claude Generated, Dec 22, 2026): 10 NVE steps of plain gfnff, md5 over the physics columns of the MD table.
usage: p1_md.py WORKDIR BIN1 [BIN2 ...]   (pattern of scripts/md_seed_reference.py, method gfnff instead of revgfnff react)"""
import hashlib, os, re, shutil, subprocess, sys
from pathlib import Path
REPO = Path(__file__).resolve().parents[2]
ANSI = re.compile(r"\x1b\[[0-9;]*m")
ROW = re.compile(r"^\s*(-?\d+\.\d+|-?nan|nan)(\s+(-?\d+\.\d+|-?nan|nan|-?inf)){13,}", re.I)
SYS = {"caffeine": REPO / "test_cases/structures/medium/caffeine.gfnff-opt.xyz",
       "bath": REPO / "test_cases/cli/simplemd/18_gfnff_rev_nve_vs_gfnff/input.xyz"}
def run(binary, wd, name, xyz, extra):
    d = Path(wd) / (name + "_" + hashlib.md5(binary.encode()).hexdigest()[:6])
    shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
    (d / "input.xyz").write_text(Path(xyz).read_text())
    args = ["-md", "input.xyz", "-method", "gfnff", "-temperature", "300", "-maxtime", "5", "-md.time_step", "0.5",
            "-md.rattle_12", "false", "-md.no_restart", "-md.seed", "42", "-threads", "1", "-verbosity", "2",
            "-md.print_frequency", "1", "-no_bmt", "-gfnff.cache_topology", "false", "-md.dump_frequency", "100000000",
            "-md.write_restart_frequency", "100000000", "-md.thermostat", "none", "-md.wall_type", "none"] + extra
    p = subprocess.run([binary] + args, cwd=d, capture_output=True, text=True, timeout=1200)
    txt = ANSI.sub("", p.stdout + p.stderr)
    rows = [" ".join(l.split()[:13]) for l in txt.splitlines() if ROW.match(l)]
    return p.returncode, len(rows), hashlib.md5(("\n".join(rows) + "\n").encode()).hexdigest()
wd = sys.argv[1]
for name, xyz in SYS.items():
    for b in sys.argv[2:]:
        print(name, b, *run(os.path.abspath(b), wd, name, xyz, []), flush=True)
