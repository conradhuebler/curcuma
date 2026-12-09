#!/usr/bin/env python3
"""Claude Generated (Dec 6, 2026, RWP-Q Q2b stage 2b): diagonal (rev_vb_bond_fade, R5) and coupling coordinate of rev_vb_evb.

Pre-registered (written before the first 2b measurement, criteria of the task, nothing changed afterwards):
  training data = the 4 symmetric stretch scans (r2SCAN-3c, F/Cl/Br/I, 25 frames) for every shape parameter
  (fade centre c, width k, coupling decay beta), h_Z = coupling that reproduces the DLPNO forward barrier of the symmetric
  TS Z-CH3-Z (9 elements F, Cl, Br, I (DLPNO, iodine ECP set), O, S, C, N, P). Selection rule for (c, k, beta) and the g form:
  minimum total scan-shape rms (one free constant per scan, 100 frames). DLPNO asymmetric TS and complexes are test only.
  K1 complexes (n = 33 DLPNO) binding MAD <= 6.0; K2 scans: EVB argmin within +-2 frames of r2SCAN, max step <= 5,
  shape rms <= 10 (each scan); K3 n = 18 (14 asymmetric + 4 iodine, DLPNO): I MAD <= 15 and forward MAD <= 20, reverse
  reported; K4 leave-one-element-out pooled (9 elements): I MAD <= 15 and forward MAD <= 20.
Diabat energies come from the code (-gfnff.rev_vb_evb true with a dummy coupling table: E_A, E_B do not depend on h);
the EVB itself is evaluated here (closed form, identical to vbEvbCalculation) and checked against the code afterwards.
Usage: q2b_evb_2b.py grid | eval c k [gform] | eval s2 [gform]   (env Q2B_BIN, Q2B_WORKERS; Q2B_CNX=1 adds R6 rev_vb_cn_exclude)"""
import json, os, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import q2b_diabats as D, q2b_evb as M, q2b_vb as V, q2b_evb_p6 as P6   # noqa: E402
K = 627.509474
BIN = os.environ.get('Q2B_BIN', D.BIN)
RCOV = dict(P6.RCOV)
ZOF = {'F': 9, 'Cl': 17, 'Br': 35, 'I': 53, 'OH': 8, 'SH': 16, 'CN': 6, 'NH2': 7, 'PH2': 15}
ATT = P6.ATT
DUMMY = ';'.join(f'{z}:0.1,1.3' for z in ZOF.values())
LINE = P6.LINE
ELEM9 = ['F', 'Cl', 'Br', 'I', 'OH', 'SH', 'CN', 'NH2', 'PH2']
IOD = ['Cl_I', 'F_I', 'I_OH', 'I_CN']


def structures():
    """name -> (sym, xyz, charge, (c, nu, x), (group a, group b))"""
    out = {}
    for n in V.names():
        sym, xyz, ch = M.S[n]
        if n.startswith('SYM_'):
            a = b = n.split('_')[1]
        else:
            a, b = n.split('_', 2)[2].split('_')[:2]
        out[n] = (sym, xyz, ch, V.atoms_of(n), (a, b))
    for t in ('NH2_NH2', 'PH2_PH2', 'NH2_F'):
        j = P6.jid_ts(t); sym, xyz = P6.geo(j); a, b = t.split('_')
        out['P6_' + t] = (sym, np.array(xyz), -1, P6.groups(sym, xyz, a, b), (a, b))
    return out


def run(st, extra):
    sym, xyz, ch, (c, nu, x), _ = st
    d = tempfile.mkdtemp(prefix='q2b2b_', dir=f'{HERE}/_tmp')
    try:
        with open(f'{d}/s.xyz', 'w') as f:
            f.write(f'{len(sym)}\n\n' + ''.join(f'{s} {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}\n' for s, p in zip(sym, xyz)))
        cmd = [BIN, '-sp', 's.xyz', '-method', 'revgfnff', '-gfnff.rev_vb_evb', 'true', *D.CSR, '-gfnff.rev_vb_evb_table', DUMMY,
               *extra, '-gfnff.rev_vb_atoms', f'{c},{nu},{x}', '-charge', str(ch), '-no_bmt', '-threads', '1', '-verbosity', '2']
        p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=600)
        out = re.sub(r'\x1b\[[0-9;]*m', '', p.stdout + p.stderr)
        L = LINE.findall(out)
        if not L:
            return {'EA': None, 'tail': out[-600:]}
        v = [float(t) for t in L[-1]]
        return {'EA': v[0], 'EB': v[1]}
    finally:
        shutil.rmtree(d, ignore_errors=True)


def svals(st):
    sym, xyz, _, (c, nu, x), (a, b) = st
    sa = np.linalg.norm(xyz[nu] - xyz[c]) / (RCOV['C'] + RCOV[ATT[a]])
    sb = np.linalg.norm(xyz[x] - xyz[c]) / (RCOV['C'] + RCOV[ATT[b]])
    return sa, sb


class Data:
    """separated species, references, geometry; independent of the diagonal variant"""
    def __init__(self):
        self.S = structures()
        rv = json.load(open(f'{HERE}/rows_vb.json'))
        for kk, r in rv.items():       # route stage-1b diabats only to let M.build find the complexes/TS (energies replaced below)
            if kk.startswith('r0r23:'):
                v, n = kk[6:].split('|'); M.R[('dA' if v == 'vA' else 'dB') + '|' + n] = dict(r, groups_ok=True)
        self.T = M.build(True)
        p6 = json.load(open(f'{HERE}/rows_p6.json'))
        self.ts = {}        # tag -> dict(name, sep_f, sep_r, ref (fwd, rev), level)
        for tag, o in self.T.items():
            ref = o.get('dlpno'); lv = 'dlpno'
            if tag in IOD or tag == 'I_I':
                en = P6.energies(tag, p6); ref = P6.barrier(en, 0, True); lv = 'dlpnoI'
            if ref is None:
                continue
            self.ts[tag] = dict(name='A1_ts_' + tag, a=o['a'], b=o['b'], sep_f=o['sep_f'], sep_r=o['sep_r'], ref=ref, lv=lv)
        for tag in ('NH2_NH2', 'PH2_PH2', 'NH2_F'):
            en = P6.energies(tag, p6); a, b = tag.split('_')
            self.ts[tag] = dict(name='P6_' + tag, a=a, b=b, sep_f=en['ia']['E_b2'] + en['mb']['E_b2'],
                                sep_r=en['ib']['E_b2'] + en['ma']['E_b2'], ref=P6.barrier(en, 0, True), lv='dlpno')
        self.cplx = []
        for tag, o in sorted(self.T.items()):
            for c in o['cplx']:
                if c['bind_ref'] is None:
                    continue
                n = f'A1_cplx_{tag}_{c["side"]}'
                sa, sb = svals(self.S[n])
                self.cplx.append(dict(name=n, a=o['a'], b=o['b'], sep=c['sep'], ref=c['bind_ref'], reactant=sa > sb))
        self.scan = {}
        for X in ('F', 'Cl', 'Br', 'I'):
            nn = [f'SYM_{X}_{k:03d}' for k in range(25)]
            self.scan[X] = (nn, np.array(M.Q.load(M.Q0, f'A1_sym_{X}')['energies_eh']) * K)
        self.sv = {n: svals(st) for n, st in self.S.items()}
        self.asym18 = sorted([t for t, o in self.ts.items() if o['a'] != o['b'] and t != 'NH2_F'
                              and o['a'] in ELEM9 and o['b'] in ELEM9])


def diabats(data, extra, key, names=None, cache=None):
    cpath = f'{HERE}/rows_2b.json'
    if cache is None:
        cache = json.load(open(cpath)) if os.path.exists(cpath) else {}
    names = names or sorted(data.S)
    todo = [n for n in names if f'{key}|{n}' not in cache]
    if todo:
        with ThreadPoolExecutor(int(os.environ.get('Q2B_WORKERS', '12'))) as ex:
            for n, r in zip(todo, ex.map(lambda n: run(data.S[n], extra), todo)):
                cache[f'{key}|{n}'] = r
        json.dump(cache, open(cpath, 'w'))
    bad = [n for n in names if cache[f'{key}|{n}']['EA'] is None]
    if bad:
        print('FAILED', key, bad[:4], cache[f'{key}|{bad[0]}'].get('tail', '')[-300:])
    return {n: cache[f'{key}|{n}'] for n in names}


def evb(EA, EB, H):
    return 0.5 * (EA + EB) - np.sqrt((0.5 * (EA - EB)) ** 2 + H * H)


def gfun(form, beta, x):
    """x = sigma - sigma0"""
    if form == 'exp':
        return np.exp(-beta * x)
    if form == 'onesided':                  # g = 1 inside the crossing distance, Gaussian decay beyond
        return np.exp(-beta * np.maximum(0.0, x) ** 2)
    raise ValueError(form)


class Model:
    def __init__(self, data, E, form='exp', beta=None, hover=None):
        self.d, self.E, self.form = data, E, form
        # s0 and h from the symmetric TS of the 9 elements
        self.s0, self.h = {}, {}
        for z in ELEM9:
            t = self.d.ts[f'{z}_{z}']; e = E[t['name']]; sa, sb = data.sv[t['name']]
            self.s0[z] = 0.5 * (sa + sb)
            m = 0.5 * (e['EA'] + e['EB']); dd = 0.5 * (e['EA'] - e['EB']); Et = t['sep_f'] + t['ref'][0] / K
            q = (m - Et) ** 2 - dd * dd
            self.h[z] = np.sqrt(q) * K if (q >= 0 and m > Et) else 0.0
        if hover:
            self.h.update(hover)
        self.beta = beta if beta is not None else self.fit_beta()

    def H12(self, a, b, n, h=None):
        h = h or self.h
        sa, sb = self.d.sv[n]
        return np.sqrt(h[a] * h[b]) / K * gfun(self.form, self.beta, sa + sb - self.s0[a] - self.s0[b])

    def E_of(self, a, b, n, h=None):
        e = self.E[n]
        return evb(e['EA'], e['EB'], self.H12(a, b, n, h))

    def scan_profiles(self, beta=None):
        b0 = self.beta if hasattr(self, 'beta') else None
        if beta is not None:
            self.beta = beta
        out = {}
        for X, (nn, r2) in self.d.scan.items():
            e = np.array([self.E_of(X, X, n) for n in nn]) * K
            ea = np.array([self.E[n]['EA'] for n in nn]) * K
            out[X] = (e, r2, ea)
        if beta is not None:
            self.beta = b0
        return out

    def scan_rss(self, beta):
        t = 0.0
        for X, (e, r2, _) in self.scan_profiles(beta).items():
            res = e - r2; res -= res.mean(); t += (res ** 2).sum()
        return t

    def fit_beta(self):
        self.beta = 0.0
        bs = np.arange(0.0, 12.0001, 0.01)
        rss = [self.scan_rss(b) for b in bs]
        return float(bs[int(np.argmin(rss))])

    def ts_err(self, tag, h=None):
        t = self.d.ts[tag]; e = self.E_of(t['a'], t['b'], t['name'], h)
        f = (e - t['sep_f']) * K - t['ref'][0]; r = (e - t['sep_r']) * K - t['ref'][1]
        return f, r, 0.5 * (f + r)

    def report(self, verbose=True):
        res = {}
        # K2
        k2 = True; rows = []
        for X, (e, r2, ea) in self.scan_profiles().items():
            am, ar, aa = int(np.argmin(e)), int(np.argmin(r2)), int(np.argmin(ea))
            step = np.max(np.abs(np.diff(e))); rms = np.std(e - r2)
            ok = abs(am - ar) <= 2 and step <= 5.0 and rms <= 10.0; k2 &= ok
            rows.append(f'{X}: argmin EVB {am} r2SCAN {ar} E_A {aa}; max step {step:.2f}; shape rms {rms:.2f} {"ok" if ok else "FAIL"}')
        res['K2'] = k2
        # K1
        be = []
        for c in self.d.cplx:
            be.append((self.E_of(c['a'], c['b'], c['name']) - c['sep']) * K - c['ref'])
        bp = [((self.E[c['name']]['EA'] if c['reactant'] else self.E[c['name']]['EB']) - c['sep']) * K - c['ref'] for c in self.d.cplx]
        res['K1'] = (np.mean(np.abs(be)), len(be), np.mean(np.abs(bp)), np.mean(be))
        # K3
        e18 = np.array([self.ts_err(t) for t in self.d.asym18])
        res['K3'] = (np.abs(e18[:, 2]).mean(), np.abs(e18[:, 0]).mean(), np.abs(e18[:, 1]).mean(), len(e18))
        e14 = np.array([self.ts_err(t) for t in self.d.asym18 if t not in IOD])
        res['K3_14'] = (np.abs(e14[:, 2]).mean(), np.abs(e14[:, 0]).mean(), np.abs(e14[:, 1]).mean(), len(e14))
        # K4 leave-one-element-out
        pool, pool_asym = [], []
        per = {}
        for z in ELEM9:
            hh = dict(self.h); hh[z] = np.mean([v for k, v in self.h.items() if k != z])
            tags = [t for t, o in self.d.ts.items() if z in (o['a'], o['b']) and o['a'] in ELEM9 and o['b'] in ELEM9]
            er = [self.ts_err(t, hh) for t in tags]
            pool += er; pool_asym += [x for t, x in zip(tags, er) if self.d.ts[t]['a'] != self.d.ts[t]['b']]
            per[z] = (len(er), np.mean([abs(x[2]) for x in er]), np.mean([abs(x[0]) for x in er]), hh[z], self.h[z])
        P = np.array(pool); PA = np.array(pool_asym)
        res['K4'] = (np.abs(P[:, 2]).mean(), np.abs(P[:, 0]).mean(), len(P))
        res['K4_asym'] = (np.abs(PA[:, 2]).mean(), np.abs(PA[:, 0]).mean(), len(PA))
        nf = self.ts_err('NH2_F')
        if verbose:
            print(f'form {self.form} beta {self.beta:.3f}; h (kcal/mol): ' + ', '.join(f'{z} {v:.1f}' for z, v in self.h.items()))
            print('  s0: ' + ', '.join(f'{z} {v:.4f}' for z, v in self.s0.items()))
            for r in rows:
                print('  K2 ' + r)
            print(f'  K2 {"met" if k2 else "NOT met"}')
            print(f'  K1 complexes n = {res["K1"][1]}: EVB binding MAD {res["K1"][0]:.2f} (mean signed {res["K1"][3]:+.2f}); physical diabat {res["K1"][2]:.2f} -> '
                  f'{"met" if res["K1"][0] <= 6.0 else "NOT met"}')
            print(f'  K3 n = {res["K3"][3]}: I MAD {res["K3"][0]:.2f}, fwd MAD {res["K3"][1]:.2f}, rev MAD {res["K3"][2]:.2f} -> '
                  f'{"met" if res["K3"][0] <= 15 and res["K3"][1] <= 20 else "NOT met"}; 14 non-iodine: I {res["K3_14"][0]:.2f} fwd {res["K3_14"][1]:.2f} rev {res["K3_14"][2]:.2f}')
            print(f'  K4 LOEO pooled n = {res["K4"][2]} (incl. symmetric TS of the left-out element): I MAD {res["K4"][0]:.2f}, fwd MAD {res["K4"][1]:.2f} -> '
                  f'{"met" if res["K4"][0] <= 15 and res["K4"][1] <= 20 else "NOT met"}; asymmetric only n = {res["K4_asym"][2]}: I {res["K4_asym"][0]:.2f} fwd {res["K4_asym"][1]:.2f}')
            for z, v in per.items():
                print(f'     {z:4s} n {v[0]:2d} I MAD {v[1]:6.1f} fwd MAD {v[2]:6.1f}  h used {v[3]:5.1f} (own {v[4]:5.1f})')
            print(f'  NH2_F (n = 1): fwd {nf[0]:+.1f} rev {nf[1]:+.1f} I {nf[2]:+.1f}')
        return res


CNX = ['-gfnff.rev_vb_cn_exclude', 'true']   # R6 (added after the first grid; same selection rule)


def variant_args(c, k, cnx=False):
    base, key = (CNX, 'cnx') if cnx else ([], '')
    if c is None:
        return base, key or 's2'
    return base + ['-gfnff.rev_vb_bond_fade', 'true', '-gfnff.rev_vb_bond_fade_center', f'{c}', '-gfnff.rev_vb_bond_fade_width', f'{k}'], \
        (key + '_' if key else '') + f'fade{c}_{k}'


def main():
    os.makedirs(f'{HERE}/_tmp', exist_ok=True)
    data = Data()
    print(f'{len(data.S)} structures; asymmetric DLPNO TS (K3) n = {len(data.asym18)}: {data.asym18}; complexes n = {len(data.cplx)}')
    mode = sys.argv[1] if len(sys.argv) > 1 else 'eval'
    cnx = os.environ.get('Q2B_CNX', '0') == '1'
    if mode == 'grid':
        scan_names = [n for X in data.scan for n in data.scan[X][0]] + [data.ts[f'{z}_{z}']['name'] for z in ELEM9]
        best = []
        if cnx:      # R6 alone (no fade) as the first candidate
            ex, key = variant_args(None, None, True)
            E = diabats(data, ex, key, scan_names)
            for form in ('exp', 'onesided'):
                m = Model(data, E, form); rss = m.scan_rss(m.beta); pr = m.scan_profiles()
                am = [int(np.argmin(pr[X][0])) - int(np.argmin(pr[X][1])) for X in pr]
                aa = [int(np.argmin(pr[X][2])) - int(np.argmin(pr[X][1])) for X in pr]
                best.append((np.sqrt(rss / 100), None, None, form, m.beta, am, aa, {z: round(v, 1) for z, v in m.h.items()}))
                print(f'c none k none {form:8s} beta {m.beta:5.2f} shape rms {np.sqrt(rss / 100):6.2f} argmin EVB-r2 {am} E_A-r2 {aa} h {best[-1][7]}', flush=True)
        for c in [float(x) for x in os.environ.get('Q2B_C', '1.35 1.4 1.45 1.5 1.55 1.6 1.7 1.8').split()]:
            for k in [float(x) for x in os.environ.get('Q2B_K', '-4 -6 -7.5 -10 -15').split()]:
                ex, key = variant_args(c, k, cnx)
                E = diabats(data, ex, key, scan_names)
                for form in ('exp', 'onesided'):
                    m = Model(data, E, form)
                    rss = m.scan_rss(m.beta)
                    pr = m.scan_profiles()
                    am = [int(np.argmin(pr[X][0])) - int(np.argmin(pr[X][1])) for X in pr]
                    aa = [int(np.argmin(pr[X][2])) - int(np.argmin(pr[X][1])) for X in pr]
                    best.append((np.sqrt(rss / 100), c, k, form, m.beta, am, aa, {z: round(v, 1) for z, v in m.h.items()}))
                    print(f'c {c:.2f} k {k:6.1f} {form:8s} beta {m.beta:5.2f} shape rms {np.sqrt(rss / 100):6.2f} argmin EVB-r2 {am} E_A-r2 {aa} h {best[-1][7]}', flush=True)
        best.sort(key=lambda x: x[0])
        print('best (selection rule: minimum scan-shape rms):', best[0])
    else:
        c = float(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2] != 's2' else None
        k = float(sys.argv[3]) if c is not None else None
        forms = (sys.argv[4:] if c is not None else sys.argv[3:]) or ['exp', 'onesided']
        ex, key = variant_args(c, k, cnx)
        E = diabats(data, ex, key)
        for form in forms:
            Model(data, E, form).report()


if __name__ == '__main__':
    main()
