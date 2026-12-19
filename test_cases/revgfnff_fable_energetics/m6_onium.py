# M6: (i) rigid scans b (proton transfer N-H...O) and c (N-H stretch) of revgfnff_pw_md/5a, r2SCAN-3c = min(RKS, BS-UKS, triplet); (ii) the 26 ORCA MD frames (meoh2, nh3). kJ/mol relative to first frame.
import json, re, glob, os; from fe import *
A5 = ROOT + '/test_cases/revgfnff_pw_md/5a'; KJ = 2625.4996
def orca_e(d):
    t = open(d + '/o.out', errors='ignore').read(); m = re.findall(r'FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)', t); return float(m[-1]) if m else None
def inp_xyz(d):
    L = open(d + '/o.inp').read().splitlines(); i = [k for k, l in enumerate(L) if l.strip().startswith('* xyz')][0]; g = []
    for l in L[i + 1:]:
        if l.strip().startswith('*'): break
        g.append(l.strip())
    return [str(len(g)), ''] + g, int(L[i].split()[2])
ARMS = {'gfnff': ('gfnff', []), 'b0': ('revgfnff', ['-gfnff.rev_preset', 'b0']), 'b2': ('revgfnff', []), 'b2_onium_off': ('revgfnff', ['-gfnff.rev_share_onium_rule', 'false']),
        'b2_overoff': ('revgfnff', ['-gfnff.rev_over_coord', 'false']), 'b2_pw': ('revgfnff', ['-gfnff.rev_over_partner_weight', 'true']), 'b2_shareoff': ('revgfnff', ['-gfnff.rev_valence_share', 'false'])}
out = {}
for scan in ('b_PT_NH_O', 'c_NH_stretch'):
    pts = sorted({re.search(scan + r'_([0-9.]+)_', os.path.basename(p)).group(1) for p in glob.glob(f'{A5}/orca/scans/{scan}_*')}, key=float)
    fr = []; ref = []
    for p in pts:
        es = [orca_e(f'{A5}/orca/scans/{scan}_{p}_{s}') for s in ('rks', 'bs', 't')]; ref.append(min(x for x in es if x is not None)); g, chg = inp_xyz(f'{A5}/orca/scans/{scan}_{p}_rks'); fr.append(g)
    res = dict(pmap([(a, (f'{scan}/{a}', fr, m, 'reperc', ex), dict(chg=chg, rundir='runs_m6')) for a, (m, ex) in ARMS.items()]))
    out[scan] = {'pts': pts, 'ref': ref, **{a: res[a] for a in ARMS}}
F = json.load(open(A5 + '/orca_frames.json')); keys = list(F)
out['frames'] = {'keys': keys, 'ref': [F[k]['best'][0] for k in keys], 'state': [F[k]['best'][1] for k in keys]}
for a, (m, ex) in ARMS.items():
    E = []; T = []
    for k in keys:
        g, chg = inp_xyz(f'{A5}/orca/frames/{k}_rks'); r = run(f'frames/{k}/{a}', [g], m, 'reperc', ex, chg=chg, rundir='runs_m6'); E.append(r['e'][0]); T.append({t: v[0] for t, v in r['terms'].items() if isinstance(v[0], (int, float))})
    out['frames'][a] = {'e': E, 'T': T}
json.dump(out, open(HERE + '/m6.json', 'w'))
for scan in ('b_PT_NH_O', 'c_NH_stretch'):
    d = out[scan]; print(scan, 'kJ/mol rel. erstem Punkt; pts  ref | ' + ' '.join(ARMS) + ' | b2 Bond OverCoord Coulomb')
    for i, p in enumerate(d['pts']):
        t = d['b2']['terms']
        print('%7s %7.0f | ' % (p, (d['ref'][i] - d['ref'][0]) * KJ) + ' '.join('%7.0f' % ((d[a]['e'][i] - d[a]['e'][0]) * KJ) for a in ARMS) + ' | ' + ' '.join('%7.0f' % ((t[k][i] - t[k][0]) * KJ) for k in ('Bond', 'OverCoord', 'Coulomb')))
d = out['frames']; run0 = {}
print('frames kJ/mol rel. fr0 des Laufs: key state ref | ' + ' '.join(ARMS) + ' | b2 Bond OverCoord ; gfnff Bond')
for i, k in enumerate(keys):
    rn = k.rsplit('_', 1)[0]; run0.setdefault(rn, i); j = run0[rn]
    print('%-18s %-3s %7.0f | ' % (k, d['state'][i], (d['ref'][i] - d['ref'][j]) * KJ) + ' '.join('%7.0f' % ((d[a]['e'][i] - d[a]['e'][j]) * KJ) for a in ARMS)
          + ' | %7.0f %7.0f ; %7.0f' % ((d['b2']['T'][i].get('Bond', 0) - d['b2']['T'][j].get('Bond', 0)) * KJ, (d['b2']['T'][i].get('OverCoord', 0) - d['b2']['T'][j].get('OverCoord', 0)) * KJ, (d['gfnff']['T'][i].get('Bond', 0) - d['gfnff']['T'][j].get('Bond', 0)) * KJ))
