#!/usr/bin/env python3
"""Copy of /var/tmp/x2ih/falsify.py (TRIHALIDE_MISPERCEPTION_FIX_STATUS.md). Two-binary falsifier (port of /var/tmp/x2s/falsify.py): GMTKN55 (2462) + MOR41 (95) + S30L-CI (90),
fresh dir per structure, full-precision batch energies. Usage: falsify.py OLD NEW CFG [OUT.json]
CFG: gfnff | rev | rec (stage-2 halogen setting + EA + pi) | recX (rec + rev_excess_bond_extend 1.8)"""
import json, os, shutil, subprocess, sys, tempfile, glob
from concurrent.futures import ThreadPoolExecutor
M = "/home/conrad/src/curcuma_branches/curcuma/test_cases"
TMP = "/var/tmp/trihal_fix/fals"; os.makedirs(TMP, exist_ok=True)
REC = ["-gfnff.rev_charge_model", "sqe", "-gfnff.rev_sqe_phase1", "true", "-gfnff.rev_excess_electron", "true",
       "-gfnff.rev_excess_mode", "harris", "-gfnff.frag_charge_model", "ensemble", "-gfnff.frag_charge_s_max", "1.2",
       "-gfnff.rev_sqe_virtual_pairs", "true", "-gfnff.rev_sqe_group_pairs_only", "true", "-gfnff.frag_charge_atomic_ea", "true",
       "-gfnff.rev_pi_excess_electron", "true"]
CFG = {"gfnff": ("gfnff", []), "rev": ("revgfnff", []), "rec": ("revgfnff", REC),
       "recX": ("revgfnff", REC + ["-gfnff.rev_excess_bond_extend", "1.8"])}
old, new, cname = sys.argv[1:4]
out = sys.argv[4] if len(sys.argv) > 4 else f"/var/tmp/trihal_fix/fals_{cname}.json"
method, flags = CFG[cname]
items = []
for x in sorted(glob.glob(f"{M}/GMTKN55-testset/*/*/struc.xyz")):
    d = os.path.dirname(x); c = s = 0
    if os.path.exists(d + "/.CHRG"): c = int(open(d + "/.CHRG").read().split()[0])
    if os.path.exists(d + "/.UHF"): s = int(open(d + "/.UHF").read().split()[0])
    items.append(("G55/" + os.path.relpath(d, M + "/GMTKN55-testset"), x, c, s))
for x in sorted(glob.glob(f"{M}/MOR41-testset/*/mol.xyz")):
    items.append(("MOR41/" + x.split("/")[-2], x, 0, 0))
for x in sorted(glob.glob(f"{M}/s30lci_test_set/_run/*/*.xyz")):
    if os.path.basename(x) not in ("A.xyz", "B.xyz", "AB.xyz"): continue
    q = int(open(x).readlines()[1].split("q=")[1].split()[0])
    items.append(("S30LCI/" + x.split("/")[-2] + "/" + os.path.basename(x), x, q, 0))


def run(binp, x, c, s):
    d = tempfile.mkdtemp(dir=TMP)
    shutil.copy(x, d + "/s.xyz")
    cmd = [binp, "-sp", "s.xyz", "-method", method, "-batch", "true", "-batch_out", "o.jsonl",
           "-gfnff.cache_topology", "false", "-charge", str(c), "-spin", str(s), "-threads", "1",
           "-verbosity", "0", "-no_bmt"] + flags
    try:
        subprocess.run(cmd, cwd=d, capture_output=True, timeout=1200)
        e = json.loads(open(d + "/o.jsonl").readline())["energy_eh"]
    except Exception:
        e = None
    shutil.rmtree(d, ignore_errors=True)
    return e


def both(it):
    n, x, c, s = it
    return n, run(old, x, c, s), run(new, x, c, s)


moved, failed, fchg, rec = [], 0, 0, {}
cnt = {"G55": 0, "MOR41": 0, "S30LCI": 0}
with ThreadPoolExecutor(int(os.environ.get("FJOBS", "16"))) as ex:
    for n, a, b in ex.map(both, items):
        cnt[n.split("/")[0]] += 1
        rec[n] = (a, b)
        if a is None or b is None:
            failed += 1; fchg += (a is None) != (b is None); continue
        if abs(a - b) > 1e-9: moved.append((n, (b - a) * 627.5094740631))
json.dump(rec, open(out, "w"))
print(f"{cname}: {cnt}, total {len(items)}; moved(|dE|>1e-9 Eh) {len(moved)}; failed {failed} (status changed {fchg})")
for n, d in sorted(moved, key=lambda t: -abs(t[1])):
    print(f"   {n}: {d:+.4f} kcal/mol")
