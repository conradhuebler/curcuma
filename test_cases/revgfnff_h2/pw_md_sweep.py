#!/usr/bin/env python3
"""react-MD campaign: -gfnff.rev_over_partner_weight (A1) against the base (A0), paired replicates.

Claude Generated (Oct 2026). Copyright (C) 2026 Conrad Huebler. Measurement only, no source change.

Protocol = scripts/revgfnff_tail_sweep.py (react topology, csvr 10 fs, rattle_12 false, seed 42,
-threads 1, verbosity 1, print every step, -no_bmt), plus: -gfnff.cache_topology false, a spherical
harmonic wall (same in both arms), trajectory dump every 10 fs. Replicates: replicate 0 = unperturbed,
1..K-1 = every atom displaced by exactly 1e-5 A (seed from (cell, replicate) only -> paired).
stdout is parsed while it streams; the trajectory file is parsed after the run; the run directory is
deleted. Nothing raw is kept unless --keep is given (subcommand one).
"""
import argparse, csv, hashlib, math, os, random, re, shutil, subprocess, sys, tempfile, time, zlib
from concurrent.futures import ProcessPoolExecutor

HARTREE_TO_KJ = 2625.4996394799
ANSI = re.compile(r"\x1b\[[0-9;]*m")
STATUS = re.compile(r"^\s*(-?\d+\.\d+|-?nan|nan)(\s+(-?\d+\.\d+|-?nan|nan|-?inf)){13,}", re.I)
REBUILD = re.compile(r"REACT rebuild #(\d+)")
HERE = os.path.dirname(os.path.abspath(__file__))
TC = os.path.dirname(HERE)
G = os.path.join(TC, "GMTKN55-testset")

# name -> (file, frame index)
SYSTEMS = {
    "w2":      (os.path.join(G, "WATER27/H2O2/struc.xyz"), 0),
    "w3":      (os.path.join(G, "WATER27/H2O3/struc.xyz"), 0),
    "w6":      (os.path.join(G, "WATER27/H2O6/struc.xyz"), 0),
    "w8":      (os.path.join(G, "WATER27/H2O8d2d/struc.xyz"), 0),
    "nh3_h2o": (os.path.join(TC, "revgfnff/ref/S/nh3_h2o_NO/points.xyz"), 9),   # d(N..O)=3.25, scan minimum
    "nh3_3":   (os.path.join(G, "PX13/nh3_3/struc.xyz"), 0),
    "fa2":     (os.path.join(G, "S22/04/struc.xyz"), 0),                        # formamide dimer
    "acoh2":   (os.path.join(TC, "structures/clusters/acetic-acid-dimer.cyclic-hb.xyz"), 0),
    "hf3":     (os.path.join(G, "PX13/hf_3/struc.xyz"), 0),
    "meoh2":   (os.path.join(G, "S66/05/struc.xyz"), 0),                        # methanol dimer
}
TEMPERATURES = [600, 1200, 2000]
ARMS = {"A0": ["-md.rev_dt_cap", "0", "-gfnff.rev_over_partner_weight", "false"],
        "A1": ["-md.rev_dt_cap", "0", "-gfnff.rev_over_partner_weight", "true"],
        "BASE": []}   # only for the flag-off == no-flag identity check
MD_SEED = 42   # H2: overridden by --md_seed
PERTURB_AMPLITUDE_A = 1.0e-5
BAD_THRESHOLD_KJ = 100.0
WALL_MARGIN_A = 2.0
WALL_TEMP = 3000.0
RCOV = {"H": 0.32, "C": 0.75, "N": 0.71, "O": 0.63, "F": 0.64}   # Pyykko 2009
ACC = ("N", "O", "F")

FIELDS = ["cell", "system", "natoms", "temperature", "replicate", "perturb_seed", "arm", "flags",
          "binary_md5", "dt_fs", "maxtime_fs", "wall_radius_A", "rows", "duration_ps", "rc",
          "t_max_k", "exploded", "explode_t_ps", "nan", "epot0_eh", "epot_min_rel_kj",
          "max_step_kj", "n_ge100", "rebuilds", "nframes", "min_hx_A", "min_hb_heavy_A",
          "frac_hx13", "frac_hb24", "frac_contact", "frac_transfer", "frac_hfree", "n_hbpairs", "wall_s"]


def read_frame(path, index):
    lines = open(path).read().splitlines()
    frames, i = [], 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        na = int(lines[i].split()[0])
        frames.append(lines[i:i + na + 2])
        i += na + 2
    blk = frames[index]
    na = int(blk[0].split()[0])
    return [(f[0], float(f[1]), float(f[2]), float(f[3])) for f in (l.split() for l in blk[2:2 + na])]


def perturb_seed(cell, rep):
    return (zlib.crc32(cell.encode()) & 0x7fffffff) * 1000 + rep


def perturbed(atoms, seed, rep):
    if rep == 0:
        return atoms
    rng = random.Random(seed)
    out = []
    for (s, x, y, z) in atoms:
        while True:
            v = [rng.gauss(0.0, 1.0) for _ in range(3)]
            n = math.sqrt(sum(c * c for c in v))
            if n > 1e-12:
                break
        out.append((s, x + v[0] * PERTURB_AMPLITUDE_A / n, y + v[1] * PERTURB_AMPLITUDE_A / n,
                    z + v[2] * PERTURB_AMPLITUDE_A / n))
    return out


def wall_radius(atoms):
    c = [sum(a[k] for a in atoms) / len(atoms) for k in (1, 2, 3)]
    return round(max(math.dist(c, a[1:]) for a in atoms) + WALL_MARGIN_A, 3)


def cells():
    return [{"cell": "%s_T%d" % (s, T), "system": s, "temperature": T} for s in SYSTEMS for T in TEMPERATURES]


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def argv_for(binary, T, dt, maxtime, dump, rwall, flags):
    return [binary, "-md", "input.xyz", "-method", "revgfnff", "-gfnff.topology_mode", "react",
            "-temperature", str(T), "-maxtime", str(maxtime), "-md.time_step", str(dt),
            "-md.thermostat", "csvr", "-md.coupling", "10", "-md.rattle_12", "false",
            "-md.no_restart", "-md.seed", str(MD_SEED), "-threads", "1", "-verbosity", "1",
            "-md.print_frequency", "1", "-no_bmt", "-gfnff.cache_topology", "false",
            "-md.dump_frequency", str(dump), "-md.write_restart_frequency", "100000000",
            "-md.wall_type", "spheric", "-md.wall_potential", "harmonic",
            "-md.wall_radius", str(rwall), "-md.wall_temp", str(WALL_TEMP)] + list(flags)


def parse_stream(lines, T):
    prev = None; pending = False; max_step = 0.0; n100 = 0; rebuilds = 0
    tmax = float("-inf"); rows = 0; last = 0.0; e0 = None; emin = float("inf")
    exploded_t = None; saw_nan = False
    for raw in lines:
        l = raw.rstrip("\n")
        if "\x1b" in l:
            l = ANSI.sub("", l)
        if not l:
            continue
        h = l[0]
        if h == " " or h == "-" or h.isdigit() or h == "n":
            if not STATUS.match(l):
                continue
            f = l.split()
            try:
                t_ps, epot, temp = float(f[0]), float(f[1]), float(f[7])
            except (IndexError, ValueError):
                continue
            rows += 1
            last = t_ps
            bad = not (epot == epot and temp == temp and abs(epot) < 1e30)
            if bad:
                saw_nan = True
                if exploded_t is None:
                    exploded_t = t_ps
            else:
                tmax = max(tmax, temp)
                if temp > 1.5 * T and exploded_t is None:
                    exploded_t = t_ps
                if e0 is None:
                    e0 = epot
                emin = min(emin, epot)
            if prev is not None and not pending and not bad and prev == prev:
                d = abs(epot - prev) * HARTREE_TO_KJ
                max_step = max(max_step, d)
                n100 += d >= BAD_THRESHOLD_KJ
            prev = epot if not bad else float("nan")
            pending = False
            continue
        m = REBUILD.search(l)
        if m:
            rebuilds = max(rebuilds, int(m.group(1)))
            pending = True
    return {"rows": rows, "duration_ps": last, "t_max_k": tmax if tmax > -1e300 else float("nan"),
            "exploded": int(exploded_t is not None), "explode_t_ps": exploded_t if exploded_t is not None else "",
            "nan": int(saw_nan), "epot0_eh": e0 if e0 is not None else float("nan"),
            "epot_min_rel_kj": (emin - e0) * HARTREE_TO_KJ if e0 is not None else float("nan"),
            "max_step_kj": max_step, "n_ge100": n100, "rebuilds": rebuilds}


def read_traj(path):
    frames = []
    with open(path) as fh:
        while True:
            l = fh.readline()
            if not l:
                break
            if not l.strip():
                continue
            na = int(l.split()[0]); fh.readline()
            fr = []
            for _ in range(na):
                f = fh.readline().split()
                fr.append((f[0], float(f[1]), float(f[2]), float(f[3])))
            frames.append(fr)
    return frames


def contact_stats(start, frames):
    """Pairs are defined on the START geometry (the unperturbed-or-perturbed input):
    bonded = d < 1.25 (rcov_i + rcov_j). H...X pairs: H with X in N/O/F, not bonded at start.
    HB pairs (D, A): D-H bonded, H...A not bonded, D...A < 3.2 A and H...A < D...A at start."""
    n = len(start)
    sym = [a[0] for a in start]
    xyz0 = [a[1:] for a in start]
    bonded = set()
    for i in range(n):
        for j in range(i + 1, n):
            if math.dist(xyz0[i], xyz0[j]) < 1.25 * (RCOV[sym[i]] + RCOV[sym[j]]):
                bonded.add((i, j)); bonded.add((j, i))
    hs = [i for i in range(n) if sym[i] == "H"]
    xs = [i for i in range(n) if sym[i] in ACC]
    hx = [(h, x) for h in hs for x in xs if (h, x) not in bonded]
    donor = {h: [x for x in xs if (h, x) in bonded] for h in hs}
    hb = set()
    for h in hs:
        for d in donor[h]:
            for a in xs:
                if a == d or (h, a) in bonded:
                    continue
                dda = math.dist(xyz0[d], xyz0[a])
                if dda < 3.2 and math.dist(xyz0[h], xyz0[a]) < dda:
                    hb.add((min(d, a), max(d, a)))
    hb = sorted(hb)
    heavy = [i for i in range(n) if sym[i] != "H"]
    min_hx = min_hb = float("inf"); c13 = c24 = cc = ctr = cfree = 0; nf = 0
    for fr in frames:
        p = [a[1:] for a in fr]
        if any(not all(v == v and abs(v) < 1e6 for v in q) for q in p):
            continue
        nf += 1
        mh = min((math.dist(p[h], p[x]) for (h, x) in hx), default=float("inf"))
        mb = min((math.dist(p[d], p[a]) for (d, a) in hb), default=float("inf"))
        min_hx = min(min_hx, mh); min_hb = min(min_hb, mb)
        a13 = mh < 1.3; a24 = mb <= 2.4
        c13 += a13; c24 += a24; cc += (a13 or a24)
        # H transfer: some H whose nearest N/O/F is not one of its start donors
        # H transfer: some H whose nearest N/O/F is not a start donor and lies within 1.3 A;
        # free H: some H whose nearest heavy atom is farther than 1.5 A (dissociated)
        tr = fr_ = False
        for h in hs:
            if donor[h] and xs:
                dn = min((math.dist(p[h], p[x]), x) for x in xs)
                if dn[1] not in donor[h] and dn[0] < 1.3:
                    tr = True
            dh = min((math.dist(p[h], p[j]) for j in heavy), default=0.0)
            if dh > 1.5:
                fr_ = True
        ctr += tr; cfree += fr_
    f = (lambda c: c / nf) if nf else (lambda c: float("nan"))
    return {"nframes": nf, "min_hx_A": min_hx, "min_hb_heavy_A": min_hb, "frac_hx13": f(c13),
            "frac_hb24": f(c24), "frac_contact": f(cc), "frac_transfer": f(ctr), "frac_hfree": f(cfree), "n_hbpairs": len(hb)}


def run_one(binary, bmd5, cell, rep, arm, dt, maxtime, scratch, keep=None):
    sysname = cell["system"]
    path, idx = SYSTEMS[sysname]
    atoms0 = read_frame(path, idx)
    seed = perturb_seed(cell["cell"], rep)
    atoms = perturbed(atoms0, seed, rep)
    rwall = wall_radius(atoms0)
    dump = max(1, int(round(10.0 / dt)))
    wd = keep if keep else tempfile.mkdtemp(prefix="pw_", dir=scratch)
    os.makedirs(wd, exist_ok=True)
    try:
        with open(os.path.join(wd, "input.xyz"), "w") as fh:
            fh.write("%d\n%s\n" % (len(atoms), cell["cell"]))
            for (s, x, y, z) in atoms:
                fh.write("%-3s %20.14f %20.14f %20.14f\n" % (s, x, y, z))
        argv = argv_for(binary, cell["temperature"], dt, maxtime, dump, rwall, ARMS[arm])
        t0 = time.time()
        p = subprocess.Popen(argv, cwd=wd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             text=True, errors="replace", bufsize=1 << 20)
        if keep:
            log = open(os.path.join(wd, "run.log"), "w")
            def gen():
                for line in p.stdout:
                    log.write(line); yield line
            st = parse_stream(gen(), cell["temperature"]); log.close()
        else:
            st = parse_stream(p.stdout, cell["temperature"])
        p.stdout.close(); rc = p.wait(); wall = time.time() - t0
        trj = None
        for root, _, files in os.walk(wd):
            for fn in files:
                if fn.endswith(".trj.xyz"):
                    trj = os.path.join(root, fn)
        frames = read_traj(trj) if trj else []
        st.update(contact_stats(atoms, frames))
    finally:
        if not keep:
            shutil.rmtree(wd, ignore_errors=True)
    st.update({"cell": cell["cell"], "system": sysname, "natoms": len(atoms), "temperature": cell["temperature"],
               "replicate": rep, "perturb_seed": seed if rep else 0, "arm": arm, "flags": " ".join(ARMS[arm]),
               "binary_md5": bmd5, "dt_fs": dt, "maxtime_fs": maxtime, "wall_radius_A": rwall, "rc": rc,
               "wall_s": round(wall, 1)})
    return st


def fmt(s):
    return {k: ("%.6g" % s[k] if isinstance(s[k], float) else s[k]) for k in FIELDS}


def cmd_sweep(a):
    bmd5 = md5(a.binary)
    cl = cells()
    if a.cells:
        want = set(a.cells.split(",")); cl = [c for c in cl if c["cell"] in want]
    jobs = [(c, r, arm) for c in cl for r in range(a.rep_offset, a.rep_offset + a.replicates) for arm in a.arms.split(",")]
    done = set()
    if os.path.isfile(a.out):
        with open(a.out) as fh:
            for r in csv.DictReader(fh):
                done.add((r["cell"], int(r["replicate"]), r["arm"]))
    jobs = [j for j in jobs if (j[0]["cell"], j[1], j[2]) not in done]
    # longest systems first for load balance
    jobs.sort(key=lambda j: -len(read_frame(*SYSTEMS[j[0]["system"]])))
    print("binary md5 %s, %d runs pending" % (bmd5, len(jobs)), flush=True)
    new = not os.path.isfile(a.out)
    fh = open(a.out, "a", newline=""); w = csv.DictWriter(fh, fieldnames=FIELDS)
    if new:
        w.writeheader()
    os.makedirs(a.scratch, exist_ok=True)
    t0 = time.time(); n = 0
    with ProcessPoolExecutor(max_workers=a.jobs) as ex:
        futs = [ex.submit(run_one, a.binary, bmd5, c, r, arm, a.dt, a.maxtime, a.scratch) for (c, r, arm) in jobs]
        from concurrent.futures import as_completed
        for fu in as_completed(futs):
            w.writerow(fmt(fu.result())); fh.flush(); n += 1
            if n % 20 == 0:
                el = time.time() - t0
                print("  %d/%d  %.0f s, ~%.0f s left" % (n, len(jobs), el, el / n * (len(jobs) - n)), flush=True)
    fh.close()


def cmd_one(a):
    bmd5 = md5(a.binary)
    c = {x["cell"]: x for x in cells()}[a.cell]
    s = run_one(a.binary, bmd5, c, a.replicate, a.arm, a.dt, a.maxtime, a.scratch, keep=a.keep or None)
    print(" ".join("%s=%s" % (k, fmt(s)[k]) for k in FIELDS))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--md_seed", type=int, default=42)
    sp = ap.add_subparsers(dest="cmd", required=True)
    for name in ("sweep", "one"):
        s = sp.add_parser(name)
        s.add_argument("--binary", required=True)
        s.add_argument("--dt", type=float, default=0.25)
        s.add_argument("--maxtime", type=float, default=20000.0)
        s.add_argument("--scratch", default=os.path.join(HERE, "_scratch"))
        if name == "sweep":
            s.add_argument("--out", required=True)
            s.add_argument("--arms", default="A0,A1")
            s.add_argument("--replicates", type=int, default=6)
            s.add_argument("--rep_offset", type=int, default=0, help="first replicate index (second independent set: 6)")
            s.add_argument("--jobs", type=int, default=16)
            s.add_argument("--cells", default="")
            s.set_defaults(fn=cmd_sweep)
        else:
            s.add_argument("--cell", required=True)
            s.add_argument("--arm", required=True)
            s.add_argument("--replicate", type=int, default=0)
            s.add_argument("--keep", default="")
            s.set_defaults(fn=cmd_one)
    a = ap.parse_args()
    global MD_SEED
    MD_SEED = a.md_seed
    sys.exit(a.fn(a) or 0)


if __name__ == "__main__":
    main()
