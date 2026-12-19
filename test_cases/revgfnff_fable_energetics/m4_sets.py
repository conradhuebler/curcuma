# M4: GMTKN55 subsets with the current binary; per structure energy + terms; per reaction signed error (kcal/mol). No spin passed to the FF (as in the Oct benchmark).
import json, sys; from fe import *
sys.path.insert(0, ROOT + '/scripts'); import gmtkn55_reactions as G
SUBS = sys.argv[1].split(','); out_name = sys.argv[2]
ARMS = {'gfnff': ('gfnff', []), 'b2': ('revgfnff', []), 'b2_onium_off': ('revgfnff', ['-gfnff.rev_share_onium_rule', 'false']),
        'b2_pw': ('revgfnff', ['-gfnff.rev_over_partner_weight', 'true']), 'b2_overoff': ('revgfnff', ['-gfnff.rev_over_coord', 'false']), 'b0': ('revgfnff', ['-gfnff.rev_preset', 'b0'])}
rxs, prob = G.load_reactions(SUBS, strict=False)
names = sorted({(r.subset, s) for r in rxs for s in r.species})
jobs = []
for sub, n in names:
    d = G.TESTSET / G.structure_dir(sub) / n; fr = read_frames(str(d / 'struc.xyz'))[:1]; chg, uhf = G.structure_meta(sub, n)
    for a, (m, ex) in ARMS.items():
        jobs.append(((sub, n, a), (f'{sub}/{n}/{a}', fr, m, 'reperc', ex), dict(chg=chg, rundir='runs_m4')))
res = pmap(jobs)
E = {a: {} for a in ARMS}; T = {a: {} for a in ARMS}
for (sub, n, a), r in res:
    E[a][f'{sub}/{n}'] = r['e'][0] if r['e'] else None
    T[a][f'{sub}/{n}'] = {k: v[0] * K for k, v in r['terms'].items() if isinstance(v[0], (int, float))}
out = {'E': E, 'T': T, 'rx': []}
for r in rxs:
    row = {'subset': r.subset, 'label': r.label, 'species': list(r.species), 'coeffs': list(r.coeffs), 'ref': r.ref}
    for a in ARMS:
        row[a] = sum(c * E[a][f'{r.subset}/{s}'] for s, c in zip(r.species, r.coeffs)) * K
        row[a + '_over'] = sum(c * T[a][f'{r.subset}/{s}'].get('OverCoord', 0.0) for s, c in zip(r.species, r.coeffs))
    out['rx'].append(row)
json.dump(out, open(HERE + '/' + out_name, 'w'))
for sub in SUBS:
    rr = [x for x in out['rx'] if x['subset'] == sub]
    print(sub, 'n=%d' % len(rr), ' | '.join('%s MAD %.2f ME %+.2f' % (a, sum(abs(x[a] - x['ref']) for x in rr) / len(rr), sum(x[a] - x['ref'] for x in rr) / len(rr)) for a in ARMS))
