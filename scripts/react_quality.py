#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 5, 2026), RWP0 of docs/REV_GFNFF_REACTIVITY_WP_2026-12-05.md. AI-generated, machine-tested only.
"""react_quality.py - one harness that scores reaction quality of a curcuma arm (RWP0).

Subcommands (details and measured numbers: docs/REV_GFNFF_REACT_QUALITY_HARNESS.md):

  make-manifest  --paths-dir DIR --out manifest.json
        DIR holds one folder per reference path with frames.xyz and ref.json (e_ref_eh in Eh, charge, mult, cls, ref_method,
        optional half_path). Classes are assigned from the folder name (see CLASS_RULES).
  static   --manifest M.json --out DIR [--preset b0 b1s] [--arm "NAME=METHOD FLAGS"] [--modes pf,react] [--workers 3]
        Energy of every reference frame per arm via `-sp -batch`. pf = topology per frame (-cache_topology false,
        -batch_reuse_topology false); react = replay of the frames in order in topology_mode react.
        Writes DIR/static.json (metrics per path and arm) and DIR/static.md (tables with n per class).
  md       --xyz F --charge Q --temperature K --maxtime FS --out DIR [--preset b2] [--replicas 6] [--perturb 1e-5]
        react MD replicas (csvr 10 fs, seed 42, dt 0.25, rev_dt_cap 0, wall = max distance from centroid + 2 A, harmonic
        3000 K, `-gfnff.disp_c6_fused false` ALWAYS: the fused D4 view makes dE_jump a measurement artefact, docs/REV_GFNFF_PT_STORM.md).
        Writes DIR/md.json: per replica event count, event times, Tmax, dE_jump sum / sum|.| / median|.| / max|.| (n), and the
        spread over replicas.
  jumps    LOG [LOG ...]    dE_jump statistics of existing react-MD logs (verbosity >= 1).

Reference kinds: a reference whose ref_method contains "GFN2" is DIAGNOSTIC only (GFN2 CI-NEB is not a reference); the tables
list these classes separately and mark them. Everything runs with -threads 1; use at most --workers processes.
"""
import argparse, glob, hashlib, json, math, os, re, shutil, statistics, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np

KC = 627.5095  # kcal/mol per Eh
ANSI = re.compile(r"\x1b\[[0-9;]*m")
DEFAULT_BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "release", "curcuma")
PRESETS = {"b0": ("B0", "revgfnff", ["-gfnff.rev_preset", "b0"]), "b1s": ("B1s", "revgfnff", ["-gfnff.rev_preset", "b1s"]),
           "b2": ("B2", "revgfnff", ["-gfnff.rev_preset", "b2"])}   # b2 = revgfnff default since Dec 6, 2026
# class by folder name prefix (first match); "N2+H" is also a NEB-TS band and carries the tag
CLASS_RULES = [("P_", "BH76-radHT"), ("B_px13", "PX13"), ("B_n2_h_n2h", "NEB-TS"), ("B_", "NEB-TS"), ("G_sncl", "SN2"), ("G_sn2", "SN2"),
               ("G_da", "DA"), ("G_cbu", "cyclobutene"), ("K5_", "scan"), ("A_", "scan")]
# the 11 reactions of the Nov 19, 2026 table (docs/REV_GFNFF_REACT_PATHS_2026-11-19.md, rows "ALL")
CORE11 = ["P_rkt03", "P_rkt21", "P_rkt06", "B_px13_h2o_2", "G_sncl", "G_sn2", "A_c2h6_CC", "K5_A2", "G_cbu", "G_da", "B_n2_h_n2h"]
REACT_FLAGS = ["-batch_reuse_topology", "true", "-gfnff.reuse_topology_check", "false", "-gfnff.topology_mode", "react"]
PF_FLAGS = ["-gfnff.cache_topology", "false", "-batch_reuse_topology", "false"]


# ----------------------------------------------------------------------------- geometry and path metrics
def read_frames(path):
    L = open(path).read().splitlines(); out = []; i = 0
    while i < len(L):
        if not L[i].strip(): i += 1; continue
        n = int(L[i].split()[0]); out.append(np.array([[float(x) for x in l.split()[1:4]] for l in L[i + 2:i + 2 + n]])); i += n + 2
    return out


def kabsch_rmsd(A, B):
    A = A - A.mean(0); B = B - B.mean(0)
    U, S, Vt = np.linalg.svd(A.T @ B); d = np.sign(np.linalg.det(U @ Vt))
    R = U @ np.diag([1, 1, d]) @ Vt
    return float(np.sqrt(((A @ R - B) ** 2).sum(1).mean()))


def arc(frames_xyz):
    X = read_frames(frames_xyz); s = [0.0]
    for a, b in zip(X[:-1], X[1:]): s.append(s[-1] + kabsch_rmsd(a, b))
    s = np.array(s); return s / s[-1]


def n_extrema(e, thr=0.5):
    """Interior local extrema of a profile (kcal/mol), slope changes only counted after the step sum exceeds thr."""
    d = np.diff(e); d = d[np.abs(d) > 1e-9]; sgn = []; acc = 0.0
    for x in d:
        acc += x
        if abs(acc) > thr:
            sg = np.sign(acc)
            if not sgn or sgn[-1] != sg: sgn.append(sg)
            acc = 0.0
    return max(0, len(sgn) - 1)


def path_metrics(e_arm, e_ref, s, half):
    """Reaction-energy error, barrier error, position of the maximum, shape rms, spurious maxima, jumps (all kcal/mol)."""
    a = (np.array(e_arm) - e_arm[0]) * KC; r = (np.array(e_ref) - e_ref[0]) * KC; N = len(r) - 1; m = {}
    iref = int(np.argmax(r)); interior = (0 < iref < N) or half; ia = int(np.argmax(a))
    m["erxn_ref"] = float(r[-1]); m["erxn"] = float(a[-1]); m["erxn_err"] = None if half else float(a[-1] - r[-1])
    m["ref_interior"] = bool(interior)
    m["bar_ref"] = float(r[iref]) if interior else None; m["bar"] = float(a.max())
    m["bar_err"] = float(a.max() - r[iref]) if interior else None
    m["ds"] = float(s[ia] - s[iref]) if interior else None            # arc-length position of the maximum
    m["dindex"] = int(ia - iref) if interior else None                # frame-index deviation of the maximum
    m["spurious_max"] = bool((not interior) and 0 < ia < N and a[ia] > max(a[0], a[-1]) + 1.0)
    dE = a - r
    m["rms_raw"] = float(np.sqrt((dE ** 2).mean()))
    m["rms_shape"] = float(np.sqrt(((dE - s * dE[-1]) ** 2).mean())) if not half else m["rms_raw"]
    m["ext_arm"] = int(n_extrema(a)); m["ext_ref"] = int(n_extrema(r)); m["ext_extra"] = max(0, m["ext_arm"] - m["ext_ref"])
    m["jumps"] = int((np.abs(np.diff(a) - np.diff(r)) > 10.0).sum())
    return m


# ----------------------------------------------------------------------------- manifest
def cmd_make_manifest(a):
    out = {"note": "frames.xyz + ref.json per path; dir is absolute", "subsets": {"core11": CORE11}, "paths": []}
    for name in sorted(os.listdir(a.paths_dir)):
        d = os.path.abspath(os.path.join(a.paths_dir, name))
        if not os.path.exists(os.path.join(d, "ref.json")): continue
        ref = json.load(open(os.path.join(d, "ref.json")))
        cls = next((c for p, c in CLASS_RULES if name.startswith(p)), "other")
        tags = ["n2h"] if name == "B_n2_h_n2h" else []
        out["paths"].append({"name": name, "dir": d, "cls": cls, "tags": tags, "n_frames": ref["n_frames"],
                             "diagnostic_ref": "GFN2" in ref.get("ref_method", "")})
    json.dump(out, open(a.out, "w"), indent=1); print("manifest:", len(out["paths"]), "paths ->", a.out)


# ----------------------------------------------------------------------------- arms and execution
def parse_arms(a):
    arms = []
    for p in (a.preset or []): arms.append(PRESETS[p.lower()])
    for spec in (a.arm or []):
        name, rest = spec.split("=", 1); tok = rest.split()
        arms.append((name, tok[0], tok[1:]))
    if not arms: arms = [PRESETS["b0"], PRESETS["b1s"]]
    return arms


def scoped(cmd, scope):
    return (["systemd-run", "--user", "--scope", "-p", "MemoryMax=12G", "-p", "OOMPolicy=continue", "--quiet"] + cmd) if scope else cmd


def run_one_static(job):
    a, entry, arm, mode, ref = job
    name, method, flags = arm; d = os.path.join(a.out, "runs", entry["name"], f"{name}_{mode}")
    res_f = os.path.join(d, "result.json")
    if os.path.exists(res_f): return (entry["name"], f"{name}/{mode}", json.load(open(res_f)))   # resume
    shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    shutil.copy(os.path.join(entry["dir"], "frames.xyz"), os.path.join(d, "f.xyz"))
    cmd = [a.bin, "-sp", "f.xyz", "-method", method, "-batch", "true", "-batch_out", "r.jsonl", "-verbosity", "0", "-threads", "1",
           "-charge", str(ref["charge"]), "-no_bmt"]
    if method.startswith("gfn2") and ref["mult"] > 1: cmd += ["-spin", str(ref["mult"] - 1)]
    cmd += (REACT_FLAGS if mode == "react" else PF_FLAGS) if method in ("gfnff", "revgfnff") else []
    if method in ("gfnff", "revgfnff") and mode == "react": cmd += ["-gfnff.cache_topology", "false"]
    cmd += flags
    p = subprocess.run(scoped(cmd, a.scope), cwd=d, capture_output=True, text=True, timeout=3600)
    open(os.path.join(d, "log.txt"), "w").write((p.stdout[-2000:] + "\n" + p.stderr[-2000:]))
    try: e = [json.loads(l).get("energy_eh") for l in open(os.path.join(d, "r.jsonl"))]
    except FileNotFoundError: e = []
    out = {"rc": p.returncode, "e": e, "cmd": " ".join(cmd)}
    json.dump(out, open(res_f, "w")); return (entry["name"], f"{name}/{mode}", out)


def stats(v):
    v = [x for x in v if x is not None]
    if not v: return {"n": 0}
    return {"n": len(v), "mean": float(np.mean(v)), "sd": float(np.std(v, ddof=1)) if len(v) > 1 else None, "median": float(np.median(v)),
            "max": float(np.max(v))}


def cmd_static(a):
    man = json.load(open(a.manifest)); arms = parse_arms(a); modes = a.modes.split(","); os.makedirs(a.out, exist_ok=True)
    refs = {e["name"]: json.load(open(os.path.join(e["dir"], "ref.json"))) for e in man["paths"]}
    jobs = []
    for e in man["paths"]:
        for arm in arms:
            for mode in (modes if arm[1] in ("gfnff", "revgfnff") else ["pf"]):
                jobs.append((a, e, arm, mode, refs[e["name"]]))
    res = {}
    with ThreadPoolExecutor(a.workers) as ex:
        for name, key, out in ex.map(run_one_static, jobs): res.setdefault(name, {})[key] = out
    per = {}
    for e in man["paths"]:
        ref = refs[e["name"]]; s = arc(os.path.join(e["dir"], "frames.xyz")); half = ref.get("half_path", False)
        P = {"cls": e["cls"], "tags": e.get("tags", []), "n_frames": ref["n_frames"], "diagnostic_ref": e["diagnostic_ref"], "arms": {}}
        for key, out in res[e["name"]].items():
            ok = out["rc"] == 0 and len(out["e"]) == ref["n_frames"] and None not in out["e"]
            P["arms"][key] = path_metrics(out["e"], ref["e_ref_eh"], s, half) if ok else None
        per[e["name"]] = P
    meta = {"bin": a.bin, "bin_md5": hashlib.md5(open(a.bin, "rb").read()).hexdigest(), "arms": [[n, m, f] for n, m, f in arms],
            "modes": modes, "date": time.strftime("%Y-%m-%d %H:%M"), "status": "AI-generated, machine-tested"}
    json.dump({"meta": meta, "paths": per}, open(os.path.join(a.out, "static.json"), "w"), indent=1)
    open(os.path.join(a.out, "static.md"), "w").write(static_tables(per, man.get("subsets", {}), [f"{n}/{m}" for n, mt, _ in arms for m in (modes if mt in ("gfnff", "revgfnff") else ["pf"])], meta))
    print("static:", len(per), "paths,", len(jobs), "runs ->", a.out)


def fmt(st):
    if st["n"] == 0: return "-"
    sd = "" if st.get("sd") is None else f" +- {st['sd']:.1f}"
    return f"{st['mean']:.1f}{sd} (n={st['n']})"


def static_tables(per, subsets, keys, meta):
    L = [f"Binary `{meta['bin']}` md5 `{meta['bin_md5']}`, {meta['date']}, {meta['status']}.", "",
         "Reference kinds: classes marked (diag) use a GFN2 CI-NEB path as stand-in: diagnostic only, not a reference.", ""]
    classes = sorted({p["cls"] + (" (diag)" if p["diagnostic_ref"] else "") for p in per.values()})
    for metric, title, key in [("erxn_err", "|dErxn| kcal/mol (mean +- sd over paths)", "abs"), ("bar_err", "|dBarrier| kcal/mol (paths with interior reference maximum)", "abs"),
                               ("rms_shape", "path-shape rms kcal/mol", "val"), ("dindex", "|index deviation of maximum| frames", "abs"),
                               ("spurious", "spurious interior maxima (paths without reference maximum): count/n", "cnt"),
                               ("ext_extra", "extra interior extrema vs reference: mean per path", "val")]:
        L += [f"**{title}**", "", "| class (paths) | " + " | ".join(keys) + " |", "|---|" + "---|" * len(keys)]
        groups = [("ALL ref r2SCAN-3c", [n for n, p in per.items() if not p["diagnostic_ref"]])] + [(c, [n for n, p in per.items() if p["cls"] + (" (diag)" if p["diagnostic_ref"] else "") == c]) for c in classes]
        for cname, names in groups:
            row = []
            for k in keys:
                if metric == "spurious":
                    ms = [per[n]["arms"].get(k) for n in names]; ms = [m for m in ms if m and not m["ref_interior"]]
                    row.append(f"{sum(m['spurious_max'] for m in ms)}/{len(ms)}" if ms else "-")
                    continue
                v = []
                for n in names:
                    m = per[n]["arms"].get(k)
                    if m and m.get(metric) is not None: v.append(abs(m[metric]) if key == "abs" else m[metric])
                row.append(fmt(stats(v)))
            L.append(f"| {cname} ({len(names)}) | " + " | ".join(row) + " |")
        L.append("")
    for sname, names in subsets.items():   # reproduction of the Nov 19 table: |dErxn|, |dBarrier|, rms shape; mean +- sd over reactions
        L += [f"**Subset {sname} (n = {len(names)} reactions; GFN2-NEB references are diagnostic)**", "", "| arm | |dErxn| | |dBarrier| | rms path shape |", "|---|---|---|---|"]
        for k in keys:
            ms = [per[n]["arms"].get(k) for n in names if n in per]; ms = [m for m in ms if m]
            L.append(f"| {k} | " + " | ".join(fmt(stats([abs(m[x]) if x != "rms_shape" else m[x] for m in ms if m.get(x) is not None])) for x in ("erxn_err", "bar_err", "rms_shape")) + " |")
        L.append("")
    nfail = {k: sum(1 for p in per.values() if p["arms"].get(k) is None) for k in keys}
    L += ["Paths without a usable result (run failed or frames missing): " + ", ".join(f"{k} {v}" for k, v in nfail.items()), ""]
    return "\n".join(L)


# ----------------------------------------------------------------------------- react MD: dE_jump and events
JUMP = re.compile(r"REACT rebuild #(\d+): .*?dE_jump = (?:n/a|([-+\d.eE]+) Eh \(([-+\d.]+) kJ/mol\))")
EVENT = re.compile(r"REACT bond (formed|broken): (\S+) \(t = ([-+\d.]+) fs\)")
ROW = re.compile(r"^\s*(\d+\.\d+)\s+(-?\d+\.\d+)\s+\S+\s+\S+\s+\S+\s+\S+\s+\S+\s+(-?\d+\.\d+)")


def parse_log(txt):
    """Events, rebuild jumps (kJ/mol), final time and Tmax of a react-MD log (verbosity >= 1). n/a jumps are counted apart."""
    txt = ANSI.sub("", txt); jumps = []; na = 0
    for m in JUMP.finditer(txt):
        if m.group(3) is None: na += 1
        else: jumps.append(float(m.group(3)))
    ev = [(float(m.group(3)), m.group(1), m.group(2)) for m in EVENT.finditer(txt)]
    rows = [(float(m.group(1)), float(m.group(3))) for m in (ROW.match(l) for l in txt.splitlines()) if m]
    ab = [abs(x) for x in jumps]
    return {"n_events": len(ev), "event_times_fs": [e[0] for e in ev], "n_rebuild": len(jumps) + na, "n_jump_measured": len(jumps), "n_jump_na": na,
            "sum_jump": float(sum(jumps)), "sum_abs_jump": float(sum(ab)), "median_abs_jump": float(statistics.median(ab)) if ab else None,
            "max_abs_jump": float(max(ab)) if ab else None,
            "frac_lt1": (sum(x < 1 for x in ab) / len(ab)) if ab else None, "frac_lt5": (sum(x < 5 for x in ab) / len(ab)) if ab else None,
            "n_ge50": sum(x >= 50 for x in ab), "last_ps": rows[-1][0] if rows else None, "tmax": max((r[1] for r in rows), default=None)}


def cmd_jumps(a):
    for f in a.logs: print(f, json.dumps(parse_log(open(f, errors="replace").read())))


def write_xyz(path, atoms, title="x"):
    with open(path, "w") as fh:
        fh.write(f"{len(atoms)}\n{title}\n")
        for s, x, y, z in atoms: fh.write(f"{s:<3s} {x:20.14f} {y:20.14f} {z:20.14f}\n")


def run_one_md(job):
    a, rep, arm, atoms = job; name, method, flags = arm
    d = os.path.join(a.out, f"{name}_r{rep}"); res_f = os.path.join(d, "result.json")
    if os.path.exists(res_f): return rep, json.load(open(res_f))   # resume
    shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    if rep > 0:  # replica: displacement of 1e-5 A in a random direction per atom (as drv7.py of the S7 campaign)
        rng = np.random.default_rng(1000 * a.perturb_seed + rep); at = []
        for (s, x, y, z) in atoms:
            v = rng.normal(size=3); v = v / np.linalg.norm(v) * a.perturb; at.append((s, x + v[0], y + v[1], z + v[2]))
        atoms = at
    write_xyz(os.path.join(d, "input.xyz"), atoms)
    c = np.mean([[x, y, z] for _, x, y, z in atoms], 0); rw = round(max(math.dist(c, (x, y, z)) for _, x, y, z in atoms) + 2.0, 3)
    cmd = [a.bin, "-md", "input.xyz", "-method", method, "-gfnff.topology_mode", "react", "-md.rev_dt_cap", "0", "-temperature", str(a.temperature),
           "-maxtime", str(a.maxtime), "-md.time_step", "0.25", "-md.thermostat", "csvr", "-md.coupling", "10", "-md.rattle_12", "false",
           "-md.no_restart", "-md.seed", "42", "-threads", "1", "-verbosity", "1", "-md.print_frequency", "10", "-no_bmt",
           "-gfnff.cache_topology", "false", "-gfnff.disp_c6_fused", "false", "-md.dump_frequency", "40", "-md.write_restart_frequency", "100000000",
           "-charge", str(a.charge)]
    if not a.no_wall: cmd += ["-md.wall_type", "spheric", "-md.wall_potential", "harmonic", "-md.wall_radius", str(rw), "-md.wall_temp", "3000"]
    cmd += flags + (a.extra.split() if a.extra else [])
    t0 = time.time(); open(os.path.join(d, "cmd.txt"), "w").write(" ".join(cmd) + "\n")
    with open(os.path.join(d, "stdout.log"), "w") as fh:
        rc = subprocess.run(scoped(cmd, a.scope), cwd=d, stdout=fh, stderr=subprocess.STDOUT, timeout=a.timeout).returncode
    out = parse_log(open(os.path.join(d, "stdout.log"), errors="replace").read()); out.update({"rc": rc, "wall_s": round(time.time() - t0, 1), "rep": rep})
    trj = glob.glob(os.path.join(d, "**", "*.trj.xyz"), recursive=True)
    out["traj_md5"] = hashlib.md5(open(trj[0], "rb").read()).hexdigest() if trj else None
    json.dump(out, open(res_f, "w")); return rep, out


def cmd_md(a):
    os.makedirs(a.out, exist_ok=True); arm = parse_arms(a)[0] if (a.preset or a.arm) else PRESETS["b2"]
    L = open(a.xyz).read().splitlines(); n = int(L[0].split()[0])
    atoms = [(l.split()[0], *map(float, l.split()[1:4])) for l in L[2:2 + n]]
    reps = list(range(0 if a.with_unperturbed else 1, a.replicas + 1))
    with ThreadPoolExecutor(a.workers) as ex: res = dict(ex.map(run_one_md, [(a, r, arm, atoms) for r in reps]))
    pert = [res[r] for r in reps if r > 0]; summ = {}
    for k in ["n_events", "tmax", "n_rebuild", "sum_jump", "sum_abs_jump", "max_abs_jump"]: summ[k] = stats([x[k] for x in pert])
    summ["first_event_fs"] = stats([x["event_times_fs"][0] for x in pert if x["event_times_fs"]])
    for j in range(1, 6): summ[f"event{j}_fs"] = stats([x["event_times_fs"][j - 1] for x in pert if len(x["event_times_fs"]) >= j])
    json.dump({"system": a.xyz, "arm": arm[0], "T": a.temperature, "maxtime_fs": a.maxtime, "perturb_A": a.perturb, "replicas": res,
               "summary_over_perturbed": summ}, open(os.path.join(a.out, "md.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in summ.items() if k in ("n_events", "tmax", "first_event_fs")}))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    def common(p):
        p.add_argument("--bin", default=DEFAULT_BIN); p.add_argument("--out", required=True)
        p.add_argument("--preset", nargs="*", help="b0, b1s and/or b2 (-gfnff.rev_preset; default static b0 b1s, md b2 = the revgfnff default since Dec 6, 2026)"); p.add_argument("--arm", action="append", help='"NAME=METHOD FLAGS"')
        p.add_argument("--workers", type=int, default=3); p.add_argument("--scope", action="store_true", help="wrap every run in systemd-run --user --scope")
    p = sub.add_parser("make-manifest"); p.add_argument("--paths-dir", required=True); p.add_argument("--out", required=True); p.set_defaults(f=cmd_make_manifest)
    p = sub.add_parser("static"); common(p); p.add_argument("--manifest", required=True); p.add_argument("--modes", default="pf,react"); p.set_defaults(f=cmd_static)
    p = sub.add_parser("md"); common(p)
    p.add_argument("--xyz", required=True); p.add_argument("--charge", type=int, default=0); p.add_argument("--temperature", type=float, required=True)
    p.add_argument("--maxtime", type=float, required=True, help="fs"); p.add_argument("--replicas", type=int, default=6); p.add_argument("--perturb", type=float, default=1e-5)
    p.add_argument("--perturb-seed", type=int, default=1); p.add_argument("--with-unperturbed", action="store_true"); p.add_argument("--no-wall", action="store_true")
    p.add_argument("--extra", default=""); p.add_argument("--timeout", type=float, default=36000); p.set_defaults(f=cmd_md)
    p = sub.add_parser("jumps"); p.add_argument("logs", nargs="+"); p.set_defaults(f=cmd_jumps)
    a = ap.parse_args(); a.f(a)


if __name__ == "__main__":
    main()
