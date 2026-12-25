#!/usr/bin/env python3
# Claude Generated (Dec 2026) - RWP-Q Q37: single points for arms A-D on GMTKN55, MOR41, S30L-CI.
# Resumable; results in energies_<arm>.json; workdirs under runs_<arm>/ (not committed).
import json, os, re, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
BIN = HERE / "bin" / "curcuma"
BOHR = 0.52917721067
ARMS = {
    "A": ["-method", "gfnff"],
    "B": ["-method", "revgfnff"],
    "C": ["-method", "revgfnff", "-gfnff.rev_over_partner_weight", "true"],
    "D": ["-method", "revgfnff"],   # repeat of B (determinism control)
}

def read_coord(path):
    atoms, inc = [], False
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s: continue
        if s.startswith("$"):
            inc = s.startswith("$coord"); continue
        if inc:
            p = s.split()
            if len(p) >= 4:
                atoms.append((p[3].capitalize(), *(float(x) * BOHR for x in p[:3])))
    return atoms

def tasks():
    t = []  # (key, xyz_text_or_path, charge, spin)
    gm = REPO / "test_cases/GMTKN55-testset"
    for sd in sorted(p for p in gm.iterdir() if p.is_dir() and p.name not in {"_utils", "_results", "_run", ".git"}):
        for md in sorted(sd.iterdir()):
            x = md / "struc.xyz"
            if not x.exists(): continue
            q = int((md / ".CHRG").read_text().strip()) if (md / ".CHRG").exists() else 0
            u = 0
            if (md / ".UHF").exists():
                tx = (md / ".UHF").read_text().strip(); u = int(tx) if tx else 0
            t.append((f"GMTKN55/{sd.name}/{md.name}", x.read_text(), q, u))
    mo = REPO / "test_cases/MOR41-testset"
    for md in sorted(mo.iterdir()):
        x = md / "mol.xyz"
        if x.exists():
            t.append((f"MOR41/{md.name}", x.read_text(), 0, 0))
    s3 = REPO / "test_cases/s30lci_test_set"
    for i in range(1, 31):
        for part in ("A", "B", "AB"):
            c = s3 / str(i) / part / "coord"
            q = int((c.parent / ".CHRG").read_text().strip()) if (c.parent / ".CHRG").exists() else 0
            at = read_coord(c)
            txt = f"{len(at)}\nS30LCI-{i}-{part}\n" + "".join(f"{e} {a:.10f} {b:.10f} {cc:.10f}\n" for e, a, b, cc in at)
            t.append((f"S30LCI/{i}/{part}", txt, q, 0))
    return t

def run_one(arm, task, root):
    key, txt, q, u = task
    wd = root / key.replace("/", "__")
    wd.mkdir(parents=True, exist_ok=True)
    (wd / "in.xyz").write_text(txt)
    cmd = [str(BIN), "-sp", "in.xyz"] + ARMS[arm] + ["-charge", str(q), "-spin", str(u), "-verbosity", "0",
           "-no_bmt", "-gfnff.cache_topology", "false", "-threads", "1"]
    try:
        p = subprocess.run(cmd, cwd=wd, capture_output=True, text=True, timeout=900)
        out = p.stdout + p.stderr
    except subprocess.TimeoutExpired:
        out = "TIMEOUT"
    m = re.search(r"Single Point Energy\s*=\s*(-?\d+\.\d+)\s*Eh", out)
    e = float(m.group(1)) if m else None
    note = None if e is not None else re.sub(r"\x1b\[[0-9;]*m", "", out)[-300:]
    shutil.rmtree(wd, ignore_errors=True)
    return key, e, note

def main():
    arms = sys.argv[1:] or list(ARMS)
    allt = tasks()
    print(len(allt), "single points per arm", flush=True)
    for arm in arms:
        f = HERE / f"energies_{arm}.json"
        res = json.loads(f.read_text()) if f.exists() else {}
        todo = [t for t in allt if t[0] not in res]
        root = HERE / f"runs_{arm}"; root.mkdir(exist_ok=True)
        t0 = time.time()
        with ThreadPoolExecutor(20) as ex:
            futs = [ex.submit(run_one, arm, t, root) for t in todo]
            for i, fu in enumerate(futs):
                k, e, note = fu.result()
                res[k] = {"e": e, "fail": note}
                if (i + 1) % 200 == 0:
                    f.write_text(json.dumps(res, indent=0)); print(arm, i + 1, "/", len(todo), f"{time.time()-t0:.0f}s", flush=True)
        f.write_text(json.dumps(res, indent=0))
        nf = sum(1 for v in res.values() if v["e"] is None)
        print(arm, "done", len(res), "failed", nf, f"{time.time()-t0:.0f}s", flush=True)

if __name__ == "__main__":
    main()
