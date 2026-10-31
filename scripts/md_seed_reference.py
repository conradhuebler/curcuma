#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Oct 31, 2026): MD bit references after the merge of devel/methods into revgfnff,
# where -md.seed started to reach the initial velocity draw. Measurement only; docs/MD_SEED_AFTER_DEVEL_MERGE.md.
#
# usage: md_seed_reference.py CURCUMA [WORKDIR]
#   A  caffeine.gfnff-opt, revgfnff react, NVE 300 K, dt 0.125 fs, 200 fs, -md.seed 42, a table row every step:
#      md5 over the physics columns of the MD table (Time .. <Virial>, columns 1-13; Remaining is a wall-clock estimate)
#   B  the three runs of cli_simplemd_18 (12 H2, 7000 K, NVE, -md.seed 42): REACT rebuild counts
# Prints each value next to the reference measured on revgfnff 014bffd8 and exits 1 on any difference.
# The reference belongs to one build configuration (default, FMA contraction on); docs/FP_CONTRACTION.md. Measured
# Oct 31, 2026: a -DCURCUMA_FP_CONTRACT_OFF=ON build of 4f615941 gives the same six values (n=1).
import hashlib, os, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CAFF = os.path.join(ROOT, "test_cases/structures/medium/caffeine.gfnff-opt.xyz")
BATH = os.path.join(ROOT, "test_cases/cli/simplemd/18_gfnff_rev_nve_vs_gfnff/input.xyz")
REF = {"caffeine_md5": "b254f2595ccd9496035c47d48294ab78", "caffeine_rows": 1601, "caffeine_rebuilds": 0,
       "t18_gfnff_dt": 0, "t18_rev_dt": 1400, "t18_rev_info": 1407}
ANSI = re.compile(r"\x1b\[[0-9;]*m")
ROW = re.compile(r"^\s*(-?\d+\.\d+|-?nan|nan)(\s+(-?\d+\.\d+|-?nan|nan|-?inf)){13,}", re.I)


def run(binary, workdir, name, xyz_text, args):
    d = os.path.join(workdir, name)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    open(os.path.join(d, "input.xyz"), "w").write(xyz_text)
    p = subprocess.run([binary, "-md", "input.xyz"] + args, cwd=d, capture_output=True, text=True, timeout=1800)
    return p.returncode, ANSI.sub("", p.stdout + p.stderr)


def caffeine(binary, workdir):
    lines = open(CAFF).read().splitlines()
    n = int(lines[0].split()[0])
    body = "".join("%-3s %20.14f %20.14f %20.14f\n" % (f[0], float(f[1]), float(f[2]), float(f[3]))
                   for f in (l.split() for l in lines[2:2 + n]))
    args = ["-method", "revgfnff", "-gfnff.topology_mode", "react", "-temperature", "300", "-maxtime", "200",
            "-md.time_step", "0.125", "-md.rattle_12", "false", "-md.no_restart", "-md.seed", "42", "-threads", "1",
            "-verbosity", "2", "-md.print_frequency", "1", "-no_bmt", "-gfnff.cache_topology", "false",
            "-md.dump_frequency", "100000000", "-md.write_restart_frequency", "100000000", "-md.rev_dt_cap", "0",
            "-md.thermostat", "none", "-md.wall_type", "none"]
    rc, txt = run(binary, workdir, "caffeine", "%d\ncaff\n%s" % (n, body), args)
    rows = [" ".join(l.split()[:13]) for l in txt.splitlines() if ROW.match(l)]
    md5 = hashlib.md5(("\n".join(rows) + "\n").encode()).hexdigest()
    return rc, {"caffeine_md5": md5, "caffeine_rows": len(rows), "caffeine_rebuilds": len(re.findall(r"REACT rebuild #", txt))}


def bath(binary, workdir, name, method, topo, dt):
    args = ["-method", method, "-gfnff.topology_mode", topo, "-temperature", "7000", "-maxtime", "2500",
            "-md.time_step", dt, "-md.print_frequency", "50", "-md.wall_type", "none", "-md.thermostat", "none",
            "-md.rattle_12", "false", "-md.seed", "42", "-md.no_restart", "-threads", "1", "-verbosity", "1", "-no_bmt"]
    rc, txt = run(binary, workdir, name, open(BATH).read(), args)
    return rc, {"t18_" + name: len(re.findall(r"REACT rebuild", txt))}


def main():
    binary = os.path.abspath(sys.argv[1])
    workdir = sys.argv[2] if len(sys.argv) > 2 else tempfile.mkdtemp(prefix="md_seed_reference_")
    with ThreadPoolExecutor(4) as ex:
        jobs = [ex.submit(caffeine, binary, workdir),
                ex.submit(bath, binary, workdir, "gfnff_dt", "gfnff", "static", "0.015625"),
                ex.submit(bath, binary, workdir, "rev_dt", "revgfnff", "react", "0.015625"),
                ex.submit(bath, binary, workdir, "rev_info", "revgfnff", "react", "0.25")]
        got, rcs = {}, []
        for j in jobs:
            rc, vals = j.result()
            rcs.append(rc)
            got.update(vals)
    bad = sum(rc != 0 for rc in rcs)
    for k, ref in REF.items():
        same = got.get(k) == ref
        bad += 0 if same else 1
        print(f"{'OK  ' if same else 'DIFF'} {k:18s} {got.get(k)}  (reference {ref})")
    print(f"exit codes {rcs}; work directory {workdir}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
