#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, RWP-Q Q33; AI-generated). Emulated scorecard axes (PREREG C4): a PA (rho counts), b sentinel
# (MAD change per set for V0/V1/V2), e sugar (rho counts), f bitwise (neutral Q5 structures with rho > 0, closed-shell false positives).
import json, sys, glob, statistics
from concurrent.futures import ThreadPoolExecutor
from q33_lib import *
import q33_eval as E
sys.path.insert(0, ROOT + '/test_cases/revgfnff_q2b_evb'); sys.path.insert(0, ROOT + '/scripts')
import f120_run as F120

R = json.load(open(HERE + '/q33_results.json'))
out = {}
for rule in ('prereg', 'L1'):
    E.RULE['fix'] = (rule == 'L1')
    o = {'sentinel': {}}
    for name in ('sent', 'gmtkn'):
        d, recs = E.load(name)
        for form in ('V1', 'V2'):
            rows, _ = E.rx_table(d, recs, form)
            par = {int(k) if k != 'other' else k: v for k, v in R[rule][form]['par'].items()}
            pars = {form: par} if form == 'V2' else {'V1': par, 'V0': {6: 1.0, 7: 1.0, 8: 1.0}}
            for sub in sorted({r['sub'] for r in rows}):
                if name == 'gmtkn' and sub not in ('BH76', 'W4-11'): continue
                rr = [r for r in rows if r['sub'] == sub]
                b2 = sum(abs(r['b2'] - r['ref']) for r in rr) / len(rr)
                ent = o['sentinel'].setdefault(sub, {'n': len(rr), 'b2': b2, 'touched': sum(1 for r in rr if any(abs(v) > 1e-9 for v in r['cz'].values()))})
                for lab, p in pars.items():
                    ent[lab] = sum(abs(E.predict(r, p, form) - r['ref']) for r in rr) / len(rr)
    # structures of the scorecard (975) and sugar: rho counts
    S = F120.structures()
    def one(s):
        sid, path, q, u = s
        txt = open(path).read(); rec = run_struct(txt, q, u, key=sid)
        F, rho, _ = free_valence(rec['Z'], rec['bonds'], q, E.RULE['fix'])
        ne = sum(rec['Z']) - q
        return sid, q, u, ne % 2, sum(1 for x in rho if x > 0)
    with ThreadPoolExecutor(4) as ex:
        st = list(ex.map(one, S))
    pa = [x for x in st if x[0].startswith('PA/')]
    o['pa'] = dict(n=len(pa), with_rho=sum(1 for x in pa if x[4]), names=[x[0] for x in pa if x[4]])
    q5 = [x for x in st if x[0].split('/')[0] in ('PX13', 'WCPT18', 'PA26', 'PArel', 'AHB21', 'W4-11', 'BH76', 'G21EA', 'G21IP')]
    neu = [x for x in q5 if x[1] == 0]
    o['bitwise'] = dict(n_q5=len(q5), n_neutral=len(neu), neutral_changed=sum(1 for x in neu if x[4]),
                        neutral_closed_shell_changed=[x[0] for x in neu if x[4] and x[3] == 0],
                        neutral_open_shell=sum(1 for x in neu if x[3] == 1), open_shell_unchanged=[x[0] for x in neu if x[3] == 1 and not x[4]],
                        cations_changed=sum(1 for x in q5 if x[1] > 0 and x[4]), anions_changed=sum(1 for x in q5 if x[1] < 0 and x[4]),
                        n_cations=sum(1 for x in q5 if x[1] > 0), n_anions=sum(1 for x in q5 if x[1] < 0))
    o['all975_closed_shell_with_rho'] = [x[0] for x in st if x[3] == 0 and x[4]]
    sug = []
    for f in sorted(glob.glob(ROOT + '/test_cases/structures/ensembles/sugar-*-dlpno-frames*.xyz')):
        for k, fr in enumerate(read_xyz_frames(f)):
            sug.append((f'{os.path.basename(f)}#{k}', fr))
    def one_s(s):
        rec = run_struct(s[1], 0, 0, key=s[0]); F, rho, _ = free_valence(rec['Z'], rec['bonds'], 0, E.RULE['fix'])
        return sum(1 for x in rho if x > 0)
    with ThreadPoolExecutor(4) as ex:
        cnt = list(ex.map(one_s, sug))
    o['sugar'] = dict(n=len(sug), with_rho=sum(1 for c in cnt if c))
    out[rule] = o
json.dump(out, open(HERE + '/q33_scorecard.json', 'w'), indent=1)
for rule, o in out.items():
    print('### rule', rule)
    for sub, e in sorted(o['sentinel'].items()):
        print(f"  {sub:7s} n={e['n']:3d} touched {e['touched']:3d} MAD b2 {e['b2']:.2f} | V0 {e['V0'] - e['b2']:+.2f} V1 {e['V1'] - e['b2']:+.2f} V2 {e['V2'] - e['b2']:+.2f}")
    print('  PA', o['pa']['n'], 'with rho', o['pa']['with_rho'], o['pa']['names'][:10])
    b = o['bitwise']; print('  bitwise', {k: (v if not isinstance(v, list) else (len(v), v[:12])) for k, v in b.items()})
    print('  closed-shell (even electrons) structures of the 975 with rho > 0:', len(o['all975_closed_shell_with_rho']), o['all975_closed_shell_with_rho'][:20])
    print('  sugar', o['sugar'])
