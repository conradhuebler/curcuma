#!/usr/bin/env python3
"""Trihalide arbiter: closed-shell X-Y-Z(-) -> X-Y + Z(-) dissociation, r2SCAN-3c (no 2c-3e SIE issue:
both ends closed shell) vs the model on two binaries. Usage: trihal.py model BIN_OLD BIN_NEW
Copy of /var/tmp/x2ih/trihal.py (X2_INTERHALOGEN_FIT_STATUS.md section 7); the r2SCAN-3c scans it
produced are in ./ref/<name>.scan.json, so only the `model` mode is reproducible from the repo.
Claude Generated (Oct 2026)."""
import json, math, os, re, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
ROOT = Path(__file__).resolve().parent / "ref"
K = 627.5094740631
# name: (X, Y, Z, r_XY guess, r_YZ guess)  Y central, Z the leaving halide
MOL = {"ClBrCl-": ("Cl", "Br", "Cl", 2.45, 2.45), "ClICl-": ("Cl", "I", "Cl", 2.56, 2.56),
       "BrIBr-": ("Br", "I", "Br", 2.71, 2.71), "FIF-": ("F", "I", "F", 2.06, 2.06),
       "FBrF-": ("F", "Br", "F", 1.91, 1.91), "ClClCl-": ("Cl", "Cl", "Cl", 2.30, 2.30),
       "BrBrBr-": ("Br", "Br", "Br", 2.54, 2.54), "III-": ("I", "I", "I", 2.92, 2.92)}
DR = [-0.15, 0.0, 0.2, 0.4, 0.6, 0.9, 1.3, 1.8, 2.5, 3.5, 5.0]


def orca_opt(name):
    X, Y, Z, a, b = MOL[name]
    d = ROOT / name; d.mkdir(exist_ok=True)
    if not (d / "opt.xyz").exists():
        (d / "opt.inp").write_text(f"! r2SCAN-3c TightSCF Opt\n%pal nprocs 4 end\n%maxcore 2000\n* xyz -1 1\n{X} 0 0 {-a:.4f}\n{Y} 0 0 0\n{Z} 0 0 {b:.4f}\n*\n")
        subprocess.run(["/opt/orca/orca", "opt.inp"], cwd=d, stdout=open(d / "opt.out", "w"), stderr=subprocess.STDOUT)
    L = (d / "opt.xyz").read_text().split("\n")[2:5]
    P = [list(map(float, l.split()[1:4])) for l in L]
    return math.dist(P[0], P[1]), math.dist(P[1], P[2])


def geoms(name, rxy, ryz):
    X, Y, Z = MOL[name][:3]
    return [[(X, -rxy), (Y, 0.0), (Z, ryz + dr)] for dr in DR]


def orca_scan(name):
    rxy, ryz = orca_opt(name)
    d = ROOT / name
    out = d / "scan.out"
    if not (out.exists() and "ORCA TERMINATED NORMALLY" in out.read_text(errors="replace")):
        blocks = []
        for g in geoms(name, rxy, ryz):
            blocks.append("! r2SCAN-3c TightSCF\n%pal nprocs 4 end\n%maxcore 2000\n* xyz -1 1\n"
                          + "".join(f"{e} 0 0 {z:.6f}\n" for e, z in g) + "*")
        (d / "scan.inp").write_text("\n$new_job\n".join(blocks) + "\n")
        subprocess.run(["/opt/orca/orca", "scan.inp"], cwd=d, stdout=open(out, "w"), stderr=subprocess.STDOUT)
    E = [float(x) for x in re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", out.read_text())]
    json.dump({"rxy": rxy, "ryz": ryz, "dr": DR, "E": E}, open(d / "scan.json", "w"))
    return name, rxy, ryz, E


REC = ["-gfnff.rev_charge_model", "sqe", "-gfnff.rev_sqe_phase1", "true", "-gfnff.rev_excess_electron", "true",
       "-gfnff.rev_excess_mode", "harris", "-gfnff.frag_charge_model", "ensemble", "-gfnff.frag_charge_s_max", "1.2",
       "-gfnff.rev_sqe_virtual_pairs", "true", "-gfnff.rev_sqe_group_pairs_only", "true",
       "-gfnff.frag_charge_atomic_ea", "true", "-gfnff.rev_pi_excess_electron", "true"]
CFG = {"gfnff": ("gfnff", []), "rev_default": ("revgfnff", []), "rec": ("revgfnff", REC),
       "recX": ("revgfnff", REC + ["-gfnff.rev_excess_bond_extend", "1.8"])}


def model(binp, frames, method, flags):
    d = tempfile.mkdtemp(dir="/var/tmp/trihal_fix/s")
    with open(d + "/s.xyz", "w") as f:
        for g in frames:
            f.write(f"{len(g)}\n\n" + "".join(f"{e} 0 0 {z:.6f}\n" for e, z in g))
    subprocess.run([binp, "-sp", "s.xyz", "-method", method, "-batch", "true", "-batch_out", "o.jsonl",
                    "-gfnff.cache_topology", "false", "-batch_reuse_topology", "false", "-charge", "-1",
                    "-threads", "1", "-verbosity", "0", "-no_bmt"] + flags, cwd=d, capture_output=True)
    R = [json.loads(l) for l in open(d + "/o.jsonl")]
    return [r["energy_eh"] for r in R], [r["terms"].get("SqeHardness", 0.0) * K for r in R]


if __name__ != "__main__":
    pass
elif sys.argv[1] == "orca":
    with ThreadPoolExecutor(3) as ex:
        for name, rxy, ryz, E in ex.map(orca_scan, MOL):
            rel = [(e - E[-1]) * K for e in E]
            print(f"{name:9s} r_eq {rxy:.3f}/{ryz:.3f}  D(eq->far) {-rel[1]:6.2f}  curve " + " ".join(f"{x:7.2f}" for x in rel))
else:
    old, new = sys.argv[2:4]
    res = {}
    for name in MOL:
        S = json.load(open(ROOT / f"{name}.scan.json"))
        G = geoms(name, S["rxy"], S["ryz"])
        ref = [(e - S["E"][-1]) * K for e in S["E"]]
        row = {"ref": ref}
        for c, (m, fl) in CFG.items():
            for tag, b in (("A", old), ("new", new)):
                E, H = model(b, G, m, fl)
                row[f"{c}|{tag}"] = ([(e - E[-1]) * K for e in E], H)
        res[name] = row
        print(f"{name}: ref D {-ref[1]:6.2f}")
        for c in CFG:
            for tag in ("A", "new"):
                v, H = row[f"{c}|{tag}"]
                rms = math.sqrt(sum((a - b) ** 2 for a, b in zip(v, ref)) / len(ref))
                print(f"   {c:12s}{tag:4s} D {-v[1]:7.2f}  rms {rms:7.2f}  max x*g {max(H):7.2f}")
    json.dump(res, open("/var/tmp/trihal_fix/trihal_model.json", "w"), indent=1)
