#!/usr/bin/env python3
"""
Structure and dynamics analysis of a water-cluster MD run (phase-change scenarios) - Claude Generated (Dec 2026).

Pure Python, no numpy. Input: multi-frame XYZ trajectory of N water molecules in the atom order O, H, H per
molecule (as written by scripts/water_phase_gen.py; GFN-FF MD keeps the order) or a run directory (newest
*.trj.xyz, plus the md.csv next to it). Time of frame k is k * dump * dt (fs).

Per time window (default 2 ps, frames averaged) the script reports

  T_kin   mean kinetic temperature of the window from md.csv (K; the CSV has one row per print_frequency steps)
  T_set   thermostat target at the window centre, from --json (global temp_schedule, first region ignored)
  Rg      radius of gyration of the O atoms about their centroid (A)
  n_big   molecules in the largest cluster (O...O <= --oo-cut, default 3.6 A, connected components)
  n_free  molecules with no O neighbour within --oo-cut (monomers)
  n_out   molecules more than --shell (2.0 A) beyond the start radius sqrt(5/3) Rg(first window), measured from the
          centroid of the largest cluster
  HB/mol  geometric hydrogen bonds per molecule, 2 x bonds / N (D...A <= 3.5 A, angle D-H...A >= 150 deg, the
          defaults of docs/TRAJPROPS.md; molecule-internal contacts excluded)
  f4, f3  fraction of molecules with exactly 4 and with >= 3 hydrogen bonds (donor plus acceptor)
  n_ice   molecules with q > 0.8 (a perfect ice Ih interior has q = 1; liquid GFN-FF water about 0.5)
  ice_a, ice_b  with --split N: molecules with q > --q-ice among the first N molecules (group A) and the rest (B);
          sol_a, sol_b: immobile molecules of the groups (the growth or shrinkage of a core or slab)
  n_solid molecules whose O moves less than --solid-cut (1.5 A^2) between the first and last frame of the window;
          rg_solid is their radius of gyration (A), the size of the immobile core
  q       Errington-Debenedetti tetrahedral order of molecules with >= 4 O neighbours within 3.6 A
          (4 nearest used; 1 = perfect tetrahedron, about 0 = ideal gas); '-' if no molecule qualifies
  MSD     mean squared displacement of O (centroid removed) between the first and last frame of the window (A^2)
  Lind    Lindemann index over the window (above 200 molecules only O-O pairs closer than 7 A in the first frame, a local index), (2/(N(N-1))) sum_ij sqrt(<r_ij^2> - <r_ij>^2) / <r_ij>, O atoms
  g1,r1   height and position of the first g_OO maximum (2.4-3.3 A), g2 the maximum at 4.2-5.0 A; the density is
          that of a uniform sphere of radius sqrt(5/3) Rg, so absolute values are only a proxy (no cell, edge effects)

  rho     mass density (g/cm3) from the cell of a periodic run (unitcell in the XYZ comment line, orthorhombic; the whole
          analysis then uses the minimum image, the Rg/n_out/g_OO columns are not meaningful in a box)
  R_wall, P_wall   wall radius (A) and mean instantaneous wall pressure (GPa, force per wall area, a wall force
          measure and not a thermodynamic pressure) of the window, from md.csv columns wall_radius_A and wall_pressure_GPa

The report does not judge a phase. "--mark key:value[:last]" prints the time, the thermostat target T_set (T_kin
without --json) and the wall radius at which a window metric first (or with :last, for the last time) crosses a
threshold in either direction, e.g. msd:3 (O mobility above 3 A^2 in 5 ps) or n_big:48. The thresholds are descriptive
choices of the user, not phase boundaries. With several runs the marks and the mean of the last quarter of the windows
are summarised as mean, sample standard deviation and n.

Usage:
  water_phase_check.py <run dir | traj.xyz> [more runs] [--dt 1.0] [--dump 10] [--window-ps 2.0]
                       [--json input.json] [--csv out.csv] [--mark msd:3,lind:0.1:last] [--mark-from 10]
Several runs (seeds): a summary of the crossing times and temperatures (mean, standard deviation, n) follows.
Exit status 0 = analysis done.
"""
import argparse
import glob
import math
import os
import sys

MASS = {'O': 15.999, 'H': 1.008}


def read_xyz(path):
    frames = []
    with open(path) as f:
        while True:
            line = f.readline()
            if not line.strip():
                break
            n = int(line.split()[0])
            comment = f.readline()
            sym, xyz = [], []
            for _ in range(n):
                p = f.readline().split()
                sym.append(p[0])
                xyz.append((float(p[1]), float(p[2]), float(p[3])))
            frames.append((sym, xyz, comment))
    return frames


def find_traj(arg):
    if os.path.isdir(arg):
        c = glob.glob(os.path.join(arg, '**', '*.trj.xyz'), recursive=True)
        if not c:
            sys.exit('no *.trj.xyz in ' + arg)
        return max(c, key=os.path.getmtime)
    return arg


def read_csv(traj):
    d = os.path.dirname(os.path.abspath(traj))
    c = glob.glob(os.path.join(d, '*.md.csv'))
    if not c:
        return None
    L = open(c[0], encoding='utf-8-sig').read().strip().split('\n')
    h = L[0].split(';')
    rows = [l.split(';') for l in L[1:] if l.strip()]
    out = {k: [] for k in h}
    for r in rows:
        if len(r) != len(h):
            continue          # incomplete last line of a run in progress
        for k, v in zip(h, r):
            try:
                out[k].append(float(v))
            except ValueError:
                out[k].append(float('nan'))
    return out


def schedule_value(json_path, t_fs, dt):
    """Global thermostat target (K) at time t_fs: 'temperature' then temp_schedule segments (steps mode only)."""
    import json
    s = json.load(open(json_path)).get('simplemd', {})
    T = float(s.get('temperature', float('nan')))
    sch = s.get('temp_schedule', '')
    if not s.get('temp_ramp', False) or not sch:
        return T
    step = t_fs / dt
    t0, cur = 0.0, T
    for seg in sch.split(';'):
        tgt, mode, val = seg.split(':')
        tgt, val = float(tgt), float(val)
        if mode != 'steps':
            return float('nan')
        if step <= t0 + val:
            return cur + (tgt - cur) * (step - t0) / val
        t0 += val
        cur = tgt
    return cur


_PBC = None   # orthorhombic cell (Lx, Ly, Lz) of the frame under analysis; None = no periodicity (minimum image otherwise)


def vec(a, b):
    """b - a, minimum image when a cell is set."""
    d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]]
    if _PBC:
        d = [d[k] - _PBC[k] * round(d[k] / _PBC[k]) for k in range(3)]
    return d


def dist(a, b):
    d = vec(a, b)
    return math.sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2])


def read_cell(comment):
    """Cell from `unitcell a b c [alpha beta gamma]` in an XYZ comment line (orthorhombic only), else None."""
    t = comment.split()
    if 'unitcell' in t:
        try:
            v = [float(x) for x in t[t.index('unitcell') + 1:t.index('unitcell') + 4]]
            return tuple(v) if len(v) == 3 else None
        except ValueError:
            return None
    return None


def components(n, adj):
    seen, comps = [False] * n, []
    for i in range(n):
        if seen[i]:
            continue
        st, comp = [i], []
        seen[i] = True
        while st:
            k = st.pop()
            comp.append(k)
            for j in adj[k]:
                if not seen[j]:
                    seen[j] = True
                    st.append(j)
        comps.append(comp)
    return comps


def neighbours(O, rcut):
    """Cell list: for every O the sorted list of (distance, j) of all other O closer than rcut (minimum image with a cell)."""
    n = len(O)
    if _PBC:
        ncell = [max(1, int(_PBC[k] // rcut)) for k in range(3)]
        key = lambda p: tuple(int((p[k] % _PBC[k]) / _PBC[k] * ncell[k]) % ncell[k] for k in range(3))
    else:
        ncell = None
        key = lambda p: (int(p[0] // rcut), int(p[1] // rcut), int(p[2] // rcut))
    cell = {}
    for i, p in enumerate(O):
        cell.setdefault(key(p), []).append(i)
    nb = [[] for _ in range(n)]
    for i, p in enumerate(O):
        kx, ky, kz = key(p)
        seen = set()
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    kk = (kx + dx, ky + dy, kz + dz)
                    if ncell:
                        kk = tuple(kk[k] % ncell[k] for k in range(3))
                    if kk in seen:
                        continue
                    seen.add(kk)
                    for j in cell.get(kk, ()):
                        if j > i:
                            d = dist(p, O[j])
                            if d < rcut:
                                nb[i].append((d, j))
                                nb[j].append((d, i))
    for l in nb:
        l.sort()
    return nb


def frame_metrics(xyz, nmol, oo_cut, hb_d, hb_a, r_start, shell, rcut=7.0):
    O = [xyz[3 * i] for i in range(nmol)]
    H = [(xyz[3 * i + 1], xyz[3 * i + 2]) for i in range(nmol)]
    nbl = neighbours(O, max(rcut, oo_cut, hb_d))
    adj = [[j for d, j in l if d <= oo_cut] for l in nbl]
    comps = components(nmol, adj)
    big = max(comps, key=len)
    n_free = sum(1 for i in range(nmol) if not adj[i])
    c = [sum(O[i][k] for i in big) / len(big) for k in range(3)]
    n_out = 0 if r_start is None else sum(1 for i in range(nmol) if dist(O[i], c) > r_start + shell)
    # hydrogen bonds D-H...A, O...O <= hb_d, angle >= hb_a
    nhb = [0] * nmol
    for i in range(nmol):
        for dd, j in nbl[i]:
            if dd > hb_d:
                break
            for h in H[i]:
                v1 = vec(h, O[i])
                v2 = vec(h, O[j])
                n1 = math.sqrt(sum(x * x for x in v1))
                n2 = math.sqrt(sum(x * x for x in v2))
                cosang = sum(a * b for a, b in zip(v1, v2)) / (n1 * n2)
                if math.degrees(math.acos(max(-1.0, min(1.0, cosang)))) >= hb_a and n2 < dd:
                    nhb[i] += 1
                    nhb[j] += 1
    # tetrahedral order q
    qs = []
    qmap = {}
    for i in range(nmol):
        nb = nbl[i]
        if len(nb) >= 4 and nb[3][0] <= oo_cut:
            s = 0.0
            for a in range(3):
                for b in range(a + 1, 4):
                    va = vec(O[i], O[nb[a][1]])
                    vb = vec(O[i], O[nb[b][1]])
                    cs = sum(x * y for x, y in zip(va, vb)) / (math.sqrt(sum(x * x for x in va)) * math.sqrt(sum(y * y for y in vb)))
                    s += (cs + 1.0 / 3.0) ** 2
            qs.append(1.0 - 3.0 / 8.0 * s)
            qmap[i] = qs[-1]
    cen = [sum(p[k] for p in O) / nmol for k in range(3)]
    rg = math.sqrt(sum((p[0] - cen[0]) ** 2 + (p[1] - cen[1]) ** 2 + (p[2] - cen[2]) ** 2 for p in O) / nmol)
    return dict(rg=rg, n_big=len(big), n_free=n_free, n_out=n_out, nhb=nhb, q=qs, n_ice=sum(1 for x in qs if x > 0.8),
                d_oo=[d for i in range(nmol) for d, j in nbl[i] if j > i], ncl=len(comps), cen=cen, nbl=nbl, qmap=qmap)


def histogram_g(d_all, nmol, rg, nframes, dr=0.1, rmax=7.0):
    R = math.sqrt(5.0 / 3.0) * max(rg, 1e-6)
    rho = nmol / (4.0 / 3.0 * math.pi * R ** 3)
    nb = int(rmax / dr)
    h = [0] * nb
    for d in d_all:
        b = int(d / dr)
        if b < nb:
            h[b] += 1
    g = []
    for b in range(nb):
        r = (b + 0.5) * dr
        shell = 4.0 * math.pi * r * r * dr
        g.append(2.0 * h[b] / (nframes * nmol * rho * shell))
    return g, dr


def analyse(traj, nmol, dt, dump, window_ps, oo_cut, hb_d, hb_a, shell, json_path, solid_cut=1.5, lind_cut=0.0, split=0, q_ice=0.8):
    global _PBC
    frames = read_xyz(traj)
    cells = [read_cell(f[2]) for f in frames]
    periodic = cells[0] is not None
    if frames[0][0][:3] != ['O', 'H', 'H'] or len(frames[0][0]) != 3 * nmol:
        sys.exit('%s: expected %d molecules in O,H,H order, got %d atoms' % (traj, nmol, len(frames[0][0])))
    csv = read_csv(traj)
    fs_per_frame = dt * dump
    wf = max(2, int(round(window_ps * 1000.0 / fs_per_frame)))
    rows = []
    r_start = None
    for w0 in range(0, len(frames) - wf + 1, wf):
        step_w = max(1, wf // 25)
        win = frames[w0:w0 + wf][::step_w]   # at most about 25 frames per window
        wcells = cells[w0:w0 + wf][::step_w]

        def run_metrics(rs):
            global _PBC
            out = []
            for f, cl in zip(win, wcells):
                _PBC = cl
                out.append(frame_metrics(f[1], nmol, oo_cut, hb_d, hb_a, rs, shell))
            _PBC = None
            return out
        ms = run_metrics(r_start)
        if r_start is None:
            r_start = math.sqrt(5.0 / 3.0) * (sum(m['rg'] for m in ms) / len(ms))
            ms = run_metrics(r_start)
        mean = lambda xs: sum(xs) / len(xs) if xs else float('nan')
        nhb_all = [x for m in ms for x in m['nhb']]
        qs = [x for m in ms for x in m['q']]
        # MSD between first and last frame, centroid removed
        def cen(f, cl=None):
            O = [f[1][3 * i] for i in range(nmol)]
            if periodic:     # undo the barostat scaling (to the cell of the window's first frame), remove the mean drift
                O = [tuple(p[k] * wcells[0][k] / cl[k] for k in range(3)) for p in O]
            c = [sum(p[k] for p in O) / nmol for k in range(3)]
            return [(p[0] - c[0], p[1] - c[1], p[2] - c[2]) for p in O]
        a, b = cen(win[0], wcells[0]), cen(win[-1], wcells[-1])
        if periodic:     # MD output is wrapped into the cell: displacement by the minimum image, mean drift removed
            _PBC = wcells[0]
            dv = [vec(p, r) for p, r in zip(a, b)]
            _PBC = None
            dm = [sum(d[k] for d in dv) / nmol for k in range(3)]
            msd_i = [sum((d[k] - dm[k]) ** 2 for k in range(3)) for d in dv]
        else:
            msd_i = [(p[0] - r[0]) ** 2 + (p[1] - r[1]) ** 2 + (p[2] - r[2]) ** 2 for p, r in zip(a, b)]
        msd = mean(msd_i)
        if split:   # ice-like molecules (q > q_ice) among the first `split` molecules and among the rest
            ice_a = mean([sum(1 for i, v in m['qmap'].items() if i < split and v > q_ice) for m in ms])
            ice_b = mean([sum(1 for i, v in m['qmap'].items() if i >= split and v > q_ice) for m in ms])
            sol_a = sum(1 for i in range(split) if msd_i[i] < solid_cut)
            sol_b = sum(1 for i in range(split, nmol) if msd_i[i] < solid_cut)
        else:
            ice_a = ice_b = sol_a = sol_b = float('nan')
        solid = [i for i in range(nmol) if msd_i[i] < solid_cut]
        n_solid = len(solid)
        rg_solid = math.sqrt(sum(a[i][0] ** 2 + a[i][1] ** 2 + a[i][2] ** 2 for i in solid) / n_solid) if solid else float('nan')
        # Lindemann index over the window: all O-O pairs (<= 200 molecules) or the pairs closer than lind_cut in the
        # first frame (default 7 A for larger clusters, a local index)
        cs = [cen(f, cl) for f, cl in zip(win, wcells)]
        _PBC = wcells[0]    # minimum image of the Lindemann distances in the cell of the first frame
        if lind_cut <= 0 and nmol <= 200:
            pairs = [(i, j) for i in range(nmol) for j in range(i + 1, nmol)]
        else:
            lc = lind_cut if lind_cut > 0 else 7.0
            pairs = [(i, j) for i in range(nmol) for d, j in ms[0]['nbl'][i] if j > i and d < lc]
        s1 = {}
        for i, j in pairs:
            s = 0.0
            s_ = 0.0
            for c in cs:
                d = dist(c[i], c[j])
                s += d
                s_ += d * d
            m1, m2 = s / len(cs), s_ / len(cs)
            s1[(i, j)] = math.sqrt(max(m2 - m1 * m1, 0.0)) / m1
        lind = mean(list(s1.values()))
        _PBC = None
        rho = mean([nmol * 18.015 * 1.66054 / (cl[0] * cl[1] * cl[2]) for cl in wcells]) if periodic else float('nan')
        g, dr = histogram_g([d for m in ms for d in m['d_oo']], nmol, mean([m['rg'] for m in ms]), len(ms))
        def gmax(lo, hi):
            idx = [k for k in range(len(g)) if lo <= (k + 0.5) * dr < hi]
            k = max(idx, key=lambda i: g[i])
            return g[k], (k + 0.5) * dr
        g1, r1 = gmax(2.4, 3.3)
        g2, _ = gmax(4.2, 5.0)
        if periodic:
            g1 = r1 = g2 = float('nan')     # the sphere density of the proxy does not apply to a periodic box
        t_mid = (w0 + 0.5 * (wf - 1)) * fs_per_frame
        if csv and 'time_ps' in csv:
            tk = [T for tp, T in zip(csv['time_ps'], csv['temperature']) if t_mid / 1000 - window_ps / 2 <= tp <= t_mid / 1000 + window_ps / 2]
            tkin = mean(tk) if tk else float('nan')
        else:
            tkin = float('nan')
        tset = schedule_value(json_path, t_mid, dt) if json_path else float('nan')
        rw = pw = float('nan')
        if csv and 'wall_radius_A' in csv:
            sel = [i for i, tp in enumerate(csv['time_ps']) if t_mid / 1000 - window_ps / 2 <= tp <= t_mid / 1000 + window_ps / 2]
            if sel:
                rw = mean([csv['wall_radius_A'][i] for i in sel])
                pw = mean([csv['wall_pressure_GPa'][i] for i in sel])
        rows.append(dict(t_ps=t_mid / 1000.0, T_kin=tkin, T_set=tset, Rg=mean([m['rg'] for m in ms]),
                         n_big=mean([m['n_big'] for m in ms]), n_free=mean([m['n_free'] for m in ms]),
                         n_out=mean([m['n_out'] for m in ms]), n_cl=mean([m['ncl'] for m in ms]),
                         hb=mean(nhb_all), f4=mean([1.0 if x == 4 else 0.0 for x in nhb_all]),
                         f3=mean([1.0 if x >= 3 else 0.0 for x in nhb_all]),
                         q=mean(qs) if qs else float('nan'), n_ice=mean([m['n_ice'] for m in ms]), msd=msd, n_solid=n_solid, rg_solid=rg_solid, lind=lind, g1=g1, r1=r1, g2=g2, R_wall=rw, P_wall=pw, rho=rho, ice_a=ice_a, ice_b=ice_b, sol_a=sol_a, sol_b=sol_b))
    return rows, csv


KEYS = ['t_ps', 'T_kin', 'T_set', 'R_wall', 'P_wall', 'rho', 'Rg', 'n_big', 'n_cl', 'n_free', 'n_out', 'hb', 'f4', 'f3', 'q', 'n_ice', 'msd', 'n_solid', 'rg_solid', 'lind', 'g1', 'r1', 'g2', 'ice_a', 'ice_b', 'sol_a', 'sol_b']


def fmt(v, w=7, p=2):
    return ('%*s' % (w, '-')) if v != v else ('%*.*f' % (w, p, v))


def mark(rows, key, value, last=False, t_from=0.0):
    """Time, T and wall radius where the window metric crosses `value` (linear interpolation between window centres)."""
    hits = []
    for i in range(1, len(rows)):
        if rows[i - 1]['t_ps'] < t_from:
            continue
        x0, x1 = rows[i - 1][key], rows[i][key]
        if x0 != x0 or x1 != x1:
            continue
        if (x0 - value) * (x1 - value) < 0 or (x1 == value and x0 != value):
            f = (value - x0) / (x1 - x0)
            ip = lambda k: rows[i - 1][k] + f * (rows[i][k] - rows[i - 1][k])
            T = ip('T_set') if rows[i]['T_set'] == rows[i]['T_set'] else ip('T_kin')
            hits.append((ip('t_ps'), T, ip('R_wall')))
    if not hits:
        return None
    return hits[-1] if last else hits[0]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('runs', nargs='+')
    ap.add_argument('--dt', type=float, default=1.0, help='time step in fs')
    ap.add_argument('--dump', type=int, default=10, help='dump_frequency (steps per trajectory frame)')
    ap.add_argument('--window-ps', type=float, default=2.0)
    ap.add_argument('--nmol', type=int, default=0, help='number of molecules (default: atoms/3 of the first frame)')
    ap.add_argument('--oo-cut', type=float, default=3.6)
    ap.add_argument('--hb-distance', type=float, default=3.5)
    ap.add_argument('--hb-angle', type=float, default=150.0)
    ap.add_argument('--solid-cut', type=float, default=1.5, help='molecules whose O moves less than this (A^2, first to last frame of a window) count as solid')
    ap.add_argument('--lind-cut', type=float, default=0.0, help='Lindemann pairs: 0 = all pairs up to 200 molecules, 7 A neighbour pairs above; or the given cutoff (A)')
    ap.add_argument('--split', type=int, default=0, help='first N molecules form group A (e.g. the ice core or slab): columns ice_a/ice_b (molecules with q above --q-ice) and sol_a/sol_b (immobile) per group')
    ap.add_argument('--q-ice', type=float, default=0.8)
    ap.add_argument('--shell', type=float, default=2.0)
    ap.add_argument('--json', default=None, help='input JSON for the T_set column (global temp_schedule)')
    ap.add_argument('--csv', default=None, help='write the window table of the first run as CSV')
    ap.add_argument('--mark-from', type=float, default=0.0, help='ignore crossings before this time (ps), e.g. an equilibration segment')
    ap.add_argument('--mark', default='', help='threshold marks, key:value[:last], comma separated')
    ap.add_argument('--quiet', action='store_true', help='summary lines only')
    a = ap.parse_args()
    marks = []
    for m in [x for x in a.mark.split(',') if x]:
        p = m.split(':')
        marks.append((p[0], float(p[1]), len(p) > 2 and p[2] == 'last', m))
    found = {m[3]: [] for m in marks}
    ends = {k: [] for k in ('ice_a', 'ice_b', 'sol_a', 'sol_b', 'rho', 'T_kin', 'Rg', 'n_big', 'n_free', 'hb', 'f4', 'q', 'n_ice', 'msd', 'n_solid', 'rg_solid', 'lind', 'P_wall')}
    for ri, run in enumerate(a.runs):
        traj = find_traj(run)
        with open(traj) as f:
            nat = int(f.readline().split()[0])
        nmol = a.nmol or nat // 3
        rows, csv = analyse(traj, nmol, a.dt, a.dump, a.window_ps, a.oo_cut, a.hb_distance, a.hb_angle, a.shell, a.json, a.solid_cut, a.lind_cut, a.split, a.q_ice)
        print('# %s: %d molecules, %d windows of %.1f ps' % (traj, nmol, len(rows), a.window_ps))
        if csv and 'etot' in csv and len(csv['etot']) > 2:
            e = csv['etot']
            print('# Etot first %.6f last %.6f Eh (thermostatted runs: no conservation expected)' % (e[0], e[-1]))
        if not a.quiet:
            print(' '.join('%7s' % k for k in KEYS))
            for r in rows:
                print(' '.join(fmt(r[k], 7, 3 if k in ('q', 'f4', 'f3', 'lind') else 2) for k in KEYS))
        if a.csv and ri == 0:
            with open(a.csv, 'w') as f:
                f.write(';'.join(KEYS) + '\n')
                for r in rows:
                    f.write(';'.join('%.5g' % r[k] for k in KEYS) + '\n')
        for key, val, last, name in marks:
            c = mark(rows, key, val, last, a.mark_from)
            if c:
                print('# mark %-12s %s crossing: t = %7.2f ps, T = %7.1f K, R_wall = %s' % (name, 'last' if last else 'first', c[0], c[1], '-' if c[2] != c[2] else '%.2f' % c[2]))
                found[name].append(c)
            else:
                print('# mark %-12s not crossed' % name)
        tail = rows[-max(1, len(rows) // 4):]
        for k in ends:
            vals = [r[k] for r in tail if r[k] == r[k]]
            if vals:
                ends[k].append(sum(vals) / len(vals))
    m = lambda x: sum(x) / len(x)
    sd = lambda x: math.sqrt(sum((v - m(x)) ** 2 for v in x) / (len(x) - 1)) if len(x) > 1 else float('nan')
    if len(a.runs) > 1:
        print('# summary over %d runs, mean +- sample standard deviation (n)' % len(a.runs))
        for key, val, last, name in marks:
            cs = found[name]
            if cs:
                rw = [c[2] for c in cs if c[2] == c[2]]
                print('#   mark %-12s n=%d  t = %.1f +- %.1f ps   T = %.0f +- %.0f K%s' % (name, len(cs), m([c[0] for c in cs]), sd([c[0] for c in cs]), m([c[1] for c in cs]), sd([c[1] for c in cs]),
                      ('   R_wall = %.1f +- %.1f A' % (m(rw), sd(rw))) if rw else ''))
            else:
                print('#   mark %-12s n=0' % name)
        print('#   last quarter of the windows: ' + '  '.join('%s %.3g +- %.2g' % (k, m(v), sd(v)) for k, v in ends.items() if v))


if __name__ == '__main__':
    main()
