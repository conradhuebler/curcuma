import json, os, re, shutil, subprocess, sys, time
from pathlib import Path
REPO = Path("/home/conrad/src/curcuma_branches/revgfnff/curcuma")
BIN = REPO / "test_cases/revgfnff_q51/curcuma_release_m"
arm, flags = sys.argv[1], sys.argv[2:]
gm = REPO / "test_cases/GMTKN55-testset"
out = Path(f"gm_{arm}.json"); res = json.loads(out.read_text()) if out.exists() else {}
t0 = time.time(); n = 0
for sd in sorted(p for p in gm.iterdir() if p.is_dir() and p.name not in {"_utils", "_results", "_run", ".git"}):
    for md in sorted(sd.iterdir()):
        x = md / "struc.xyz"; key = f"GMTKN55/{sd.name}/{md.name}"
        if not x.exists() or key in res: continue
        q = int((md / ".CHRG").read_text().strip()) if (md / ".CHRG").exists() else 0
        u = 0
        if (md / ".UHF").exists():
            tx = (md / ".UHF").read_text().strip(); u = int(tx) if tx else 0
        wd = Path("w") / arm / key.replace("/", "__"); wd.mkdir(parents=True, exist_ok=True)
        shutil.copy(x, wd / "in.xyz")
        try:
            p = subprocess.run([str(BIN), "-sp", "in.xyz", "-method", "revgfnff"] + flags + ["-charge", str(q), "-spin", str(u), "-verbosity", "0", "-no_bmt",
                                "-gfnff.cache_topology", "false", "-threads", "1"], cwd=wd, capture_output=True, text=True, timeout=900)
            m = re.search(r"Single Point Energy\s*=\s*(-?\d+\.\d+)\s*Eh", p.stdout + p.stderr)
        except subprocess.TimeoutExpired:
            m = None
        res[key] = {"e": float(m.group(1)) if m else None}
        shutil.rmtree(wd, ignore_errors=True); n += 1
        if n % 300 == 0: out.write_text(json.dumps(res)); print(n, f"{time.time()-t0:.0f}s", flush=True)
out.write_text(json.dumps(res)); print("done", len(res), sum(1 for v in res.values() if v["e"] is None), f"{time.time()-t0:.0f}s")
