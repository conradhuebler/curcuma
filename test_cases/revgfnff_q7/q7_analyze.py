#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 8, 2026, RWP-Q Q7; AI-generated, machine-tested only).
"""Q7 analysis of the runs of q7_md.py (criteria fixed before the runs, docs/REV_GFNFF_Q7_HYSTERESIS_MD_2026-12-08.md).

Proton coordinate: for every H and frame the nearest and second-nearest heavy atom (O, Cl). An exchange is a change of
the nearest heavy atom. An exchange with return is a triple of consecutive assignment segments A -> B -> A (A != B).
Metric 1 per return event: pre frame = last frame of the first A segment, bin b = floor((r_HA - r_HB) / 0.05 A) there;
post frame = first frame of the second A segment with the same bin of (r_HA - r_HB); dE = Epot(post) - Epot(pre)
(kcal/mol). Events without such a post frame are counted as 'unmatched'. Reference distribution (context only, not a
criterion): Epot(t + dt) - Epot(t) at random t of the same run with the dt of each event (20 draws per event).
react_HB: a 'REACT bond formed: H-B' line of the md.log inside the B segment (+- 1 fs), i.e. the react topology bonded
the proton to B during the excursion.
Arm 2: linear regression of Etot (csv, Eh incl. wall) over time -> kcal/mol/ps; exchanges from the 1 fs trajectory.
Arm 3: dE_jump statistics of the md.log (scripts/react_quality.py parse_log), count |dE_jump| > 20 kcal/mol.

usage: python3 q7_analyze.py [--runs DIR] [--out JSON]
"""
import argparse, glob, gzip, json, os, random, re, statistics, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'scripts'))
from react_quality import parse_log, JUMP  # noqa: E402

EH = 627.5094740631
ANSI = re.compile(r'\x1b\[[0-9;]*m')
FORMED = re.compile(r'REACT bond formed: ([A-Z][a-z]?)(\d+)-([A-Z][a-z]?)(\d+) \(t = ([-+\d.]+) fs\)')
BIN = 0.05


def read_trj(path):
    """Frames (t_fs, Epot_Eh, xyz) and element list; the duplicated t = 0 frame is dropped (first one kept)."""
    L = (gzip.open(path, 'rt') if path.endswith('.gz') else open(path)).read().splitlines(); n = int(L[0]); nf = len(L) // (n + 2)
    el = [L[2 + i].split()[0] for i in range(n)]
    ts, es, X, seen = [], [], [], set()
    for f in range(nf):
        c = L[f * (n + 2) + 1].split()
        t = float(c[0]); e = float(c[c.index('Energy') + 2])
        if t in seen: continue
        seen.add(t)
        X.append(np.array([[float(v) for v in L[f * (n + 2) + 2 + i].split()[1:4]] for i in range(n)]))
        ts.append(t); es.append(e)
    return np.array(ts), np.array(es), np.array(X), el


def assignments(X, el):
    H = [i for i, s in enumerate(el) if s == 'H']; Hv = [i for i, s in enumerate(el) if s != 'H']
    D = np.linalg.norm(X[:, H, None, :] - X[:, None, Hv, :], axis=3)   # frames x nH x nHeavy
    order = np.argsort(D, axis=2)
    near = np.array(Hv)[order[:, :, 0]]
    return H, Hv, D, near


def segments(seq):
    seg, s0 = [], 0
    for k in range(1, len(seq) + 1):
        if k == len(seq) or seq[k] != seq[s0]:
            seg.append((int(seq[s0]), s0, k - 1)); s0 = k
    return seg


def jumps(log):
    """parse_log() plus the number of measured rebuild jumps with |dE_jump| > 20 kcal/mol (83.68 kJ/mol)."""
    j = parse_log(log); txt = ANSI.sub('', log)
    j['n_gt20'] = sum(1 for m in JUMP.finditer(txt) if m.group(3) is not None and abs(float(m.group(3))) > 20 * 4.184)
    return j


def formed_pairs(log):
    out = []
    for m in FORMED.finditer(ANSI.sub('', log)):
        a, b = int(m.group(2)) - 1, int(m.group(4)) - 1
        out.append((min(a, b), max(a, b), float(m.group(5))))
    return out


def analyse_nvt(d, rng):
    trj = glob.glob(f'{d}/**/*.trj.xyz*', recursive=True)[0]
    t, E, X, el = read_trj(trj)
    H, Hv, D, near = assignments(X, el)
    hvpos = {a: k for k, a in enumerate(Hv)}
    log = open(f'{d}/md.log', errors='replace').read()
    fp = formed_pairs(log)
    n_exch = 0; events = []
    for hk, h in enumerate(H):
        seg = segments(near[:, hk]); n_exch += len(seg) - 1
        for i in range(len(seg) - 2):
            (A, a0, a1), (B, b0, b1), (A2, c0, c1) = seg[i], seg[i + 1], seg[i + 2]
            if A2 != A: continue
            x = D[:, hk, hvpos[A]] - D[:, hk, hvpos[B]]
            b = np.floor(x[a1] / BIN)
            post = [k for k in range(c0, c1 + 1) if np.floor(x[k] / BIN) == b]
            ev = {'H': h + 1, 'A': A + 1, 'B': B + 1, 't_pre': t[a1], 'res_B_fs': t[b1] - t[b0] + (t[1] - t[0]),
                  'bin': float(b * BIN), 'react_HB': any((p0, p1) == (min(h, B), max(h, B)) and t[b0] - 1 <= tf <= t[b1] + 1 for p0, p1, tf in fp)}
            if not post:
                ev['matched'] = False; events.append(ev); continue
            k = post[0]; dt = k - a1
            ev.update(matched=True, t_post=t[k], dt_fs=t[k] - t[a1], dE=(E[k] - E[a1]) * EH)
            ref = []
            for _ in range(20):
                j = rng.randrange(0, len(E) - dt); ref.append((E[j + dt] - E[j]) * EH)
            ev['ref'] = ref; events.append(ev)
    # S1 (supplementary, defined after the arm-1 runs showed no proton exchange; not a pre-registered criterion):
    # form/break cycles of react X-H bonds. Pre frame = frame at the 'bond formed' time, bin b of r_XH there;
    # post frame = first frame >= 1 fs later with r_XH in bin b and moving outward (r rising); dE = Epot(post) - Epot(pre).
    cyc = []
    dtf = t[1] - t[0]
    for a, b, tf in fp:
        if (el[a] == 'H') == (el[b] == 'H'): continue
        k0 = int(round((tf - t[0]) / dtf))
        if k0 < 0 or k0 >= len(t) - 2: continue
        r = np.linalg.norm(X[:, a] - X[:, b], axis=1); bb = np.floor(r[k0] / BIN)
        post = [k for k in range(k0 + max(1, int(round(1.0 / dtf))), len(t) - 1) if np.floor(r[k] / BIN) == bb and r[k + 1] > r[k]]
        if not post: continue
        k = post[0]; dk = k - k0
        ref = [(E[j + dk] - E[j]) * EH for j in (rng.randrange(0, len(E) - dk) for _ in range(5))]
        cyc.append({'pair': f'{el[a]}{a + 1}-{el[b]}{b + 1}', 't_form': tf, 'dt_fs': t[k] - t[k0], 'r': float(r[k0]), 'dE': (E[k] - E[k0]) * EH, 'ref': ref})
    return {'dir': d, 'n_frames': len(t), 'n_exchanges': n_exch, 'events': events, 'cycles': cyc, 's2': s2_crossings(t, E, X, el, rng),
            'jumps': jumps(log)}


THR = {('H', 'O'): 1.605, ('Cl', 'H'): 2.165}   # median r (A) of the react 'bond formed' X-H events, arm 1 (every third run)


def s2_crossings(t, E, X, el, rng):
    """S2 (supplementary, defined after arm 1; same definition for react and constant runs): every inward crossing of
    r_XH below the react formation distance THR (pair not the nearest heavy atom of H at the crossing). Pre frame = first
    frame below THR, bin b; post = first frame >= 1 fs later with r in bin b and r rising; dE = Epot(post) - Epot(pre)."""
    H, Hv, D, near = assignments(X, el)
    dtf = t[1] - t[0]; gap = max(1, int(round(1.0 / dtf))); out = []
    for hk in range(len(H)):
        for xk, x in enumerate(Hv):
            thr = THR.get(tuple(sorted((el[x], 'H'))))
            if thr is None: continue
            r = D[:, hk, xk]
            for k in np.where((r[:-1] >= thr) & (r[1:] < thr))[0] + 1:
                if near[k, hk] == x or k >= len(t) - 2: continue
                bb = np.floor(r[k] / BIN)
                post = [j for j in range(k + gap, len(t) - 1) if np.floor(r[j] / BIN) == bb and r[j + 1] > r[j]]
                if not post: continue
                j = post[0]; dk = j - k
                ref = [(E[i + dk] - E[i]) * EH for i in (rng.randrange(0, len(E) - dk) for _ in range(5))]
                out.append({'dt_fs': t[j] - t[k], 'dE': (E[j] - E[k]) * EH, 'ref': ref, 'elem': el[x]})
    return out


def analyse_nve(d):
    csv = glob.glob(f'{d}/**/*.md.csv', recursive=True)[0]
    rows = [r for r in (l.split(';') for l in open(csv, encoding='utf-8-sig').read().splitlines()[1:]) if len(r) >= 16]
    tt = np.array([float(r[1]) for r in rows]); et = np.array([float(r[6]) for r in rows]) * EH
    Tk = np.array([float(r[8]) for r in rows])
    slope, icpt = np.polyfit(tt, et, 1)
    res = et - (slope * tt + icpt)
    trj = glob.glob(f'{d}/**/*.trj.xyz*', recursive=True)[0]
    _, _, X, el = read_trj(trj)
    H, Hv, D, near = assignments(X, el)
    n_exch = sum(len(segments(near[:, hk])) - 1 for hk in range(len(H)))
    log = open(f'{d}/md.log', errors='replace').read()
    return {'dir': d, 't_end_ps': float(tt[-1]), 'slope_kcal_per_ps': float(slope), 'etot_rms_resid': float(res.std()),
            'etot_end_minus_start': float(et[-1] - et[0]), 'max_step_detot': float(np.max(np.abs(np.diff(et)))),
            'T_mean': float(Tk.mean()), 'T_max': float(Tk.max()), 'n_exchanges': n_exch, 'jumps': jumps(log)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--runs', default=f'{HERE}/runs'); ap.add_argument('--out', default=f'{HERE}/q7_results.json')
    a = ap.parse_args(); rng = random.Random(7)
    out = {'arm1': {}, 'nve': {}}
    for d in sorted(glob.glob(f'{a.runs}/arm1/*')):
        out['arm1'][os.path.basename(d)] = analyse_nvt(d, rng)
    out['arm1c'] = {}
    for d in sorted(glob.glob(f'{a.runs}/arm1c/*')):
        if os.path.exists(f'{d}/result.json'): out['arm1c'][os.path.basename(d)] = analyse_nvt(d, rng)
    for d in sorted(glob.glob(f'{a.runs}/nve/*')):
        out['nve'][os.path.basename(d)] = analyse_nve(d)
    json.dump(out, open(a.out, 'w'), indent=1, default=float)
    print('wrote', a.out)


if __name__ == '__main__':
    main()
