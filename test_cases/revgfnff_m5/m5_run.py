#!/usr/bin/env python3
"""M5 (Claude Generated, Dec 23, 2026): OPT and 200-step NVE MD of the molecules prepared by m5_prep.py, old vs new binary.
usage: m5_run.py WORK OLD NEW JOBS  -> WORK/results.json (per molecule and binary: opt energy/iterations, MD table summary, md5 of rows)"""
import hashlib, json, os, re, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
W, OLD, NEW, J = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
meta = json.load(open(os.path.join(W, "meta.json")))
ANSI = re.compile(r"\x1b\[[0-9;]*m")
ROW = re.compile(r"^\s*(\d+\.\d+)\s+(-?\d+\.\d+)\s+-?\d+\.\d+\s+(-?\d+\.\d+)")

def run(b, d, mol, mode):
    m = meta[mol]; rd = os.path.join(W, mol, b[0] + "_" + mode); shutil.rmtree(rd, ignore_errors=True); os.makedirs(rd)
    shutil.copy(os.path.join(W, mol, "t.xyz"), rd)
    base = ["-method", "gfnff", "-no_bmt", "-threads", "1", "-verbosity", "1", "-gfnff.cache_topology", "false"]
    if m["charge"]: base += ["-charge", str(m["charge"])]
    if m["spin"]: base += ["-spin", str(m["spin"])]
    if mode == "opt": cmd = [d, "-opt", "t.xyz"] + base
    else: cmd = [d, "-md", "t.xyz"] + base + ["-md.max_time", "100", "-md.time_step", "0.5", "-md.thermostat", "none",
              "-md.temperature", "300", "-md.seed", "7", "-md.print_frequency", "1", "-md.dump_frequency", "1000000", "-md.write_restart_frequency", "-1"]
    p = subprocess.run(cmd, cwd=rd, capture_output=True, text=True, timeout=3600)
    txt = ANSI.sub("", p.stdout + p.stderr); open(os.path.join(rd, "run.log"), "w").write(txt)
    r = {"rc": p.returncode, "nan": bool(re.search(r"\bnan\b|\binf\b", "\n".join(l for l in txt.split("\n") if not ROW.match(l) and "Remaining" not in l), re.I)) or any(ROW.match(l) is None and re.match(r"^\s+\d+\.\d+\s", l) for l in txt.split("\n"))}
    if mode == "opt":
        rows = [l.split() for l in txt.split("\n") if re.match(r"^\s+\d+\s+-?\d+\.\d+\s+-?\d+\.\d+\s+\d", l)]
        r["iters"] = int(rows[-1][0]) if rows else None; r["E"] = float(rows[-1][1]) if rows else None; r["gnorm"] = float(rows[-1][4]) if rows else None
        r["xyzE"] = None
        f = os.path.join(rd, "t.opt.xyz")
        if os.path.exists(f):
            mm = re.search(r"Energy =\s+(-?\d+\.\d+)", open(f).read()); r["xyzE"] = float(mm.group(1)) if mm else None
    else:
        rows = [l for l in txt.split("\n") if ROW.match(l)]
        r["nrows"] = len(rows); r["md5"] = hashlib.md5("\n".join(" ".join(l.split()[:13]) for l in rows).encode()).hexdigest()  # columns up to Virial; Remaining (wall estimate) and dt left out
        ep = [float(ROW.match(l).group(2)) for l in rows]; et = [float(ROW.match(l).group(3)) + 0 for l in rows]
        # columns: time Epot <Epot> Ekin <Ekin> Etot ...
        et = [float(l.split()[5]) for l in rows]
        r["epot"] = ep; r["etot"] = et
    return r

def job(mol):
    out = {}
    for b, d in (("old", OLD), ("new", NEW)):
        out[b] = {"opt": run(b, d, mol, "opt"), "md": run(b, d, mol, "md")}
    return mol, out

with ThreadPoolExecutor(J) as ex: res = dict(ex.map(job, meta))
json.dump({"meta": meta, "res": res}, open(os.path.join(W, "results.json"), "w"))
print("done", len(res))
