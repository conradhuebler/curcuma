# M9: IL16 with charge_groups ionpairs under b2; E_over residuals of the onium/contact block (IL16 187/202/212/227, PArel sugar2, S30L-CI 24, MOR41 PR17)
import json, sys, os; from fe import *
sys.path.insert(0, ROOT + '/scripts'); import gmtkn55_reactions as G
IP = ['-gfnff.charge_groups', 'ionpairs']
ARMS = {'b2': [], 'b2_ip': IP, 'b2_ip_onium_off': IP + ['-gfnff.rev_share_onium_rule', 'false'], 'b2_ip_q2': IP + ['-gfnff.ion_q2_k', '2.74'], 'b2_ip_arom': IP + ['-gfnff.ionpair_aromatic', 'true']}
rxs, _ = G.load_reactions(['IL16'], strict=False); names = sorted({s for r in rxs for s in r.species}); E = {a: {} for a in ARMS}; T = {a: {} for a in ARMS}
jobs = []
for n in names:
    d = G.TESTSET / G.structure_dir('IL16') / n; fr = read_frames(str(d / 'struc.xyz'))[:1]; chg, _u = G.structure_meta('IL16', n)
    for a, ex in ARMS.items(): jobs.append(((n, a), (f'IL16/{n}/{a}', fr, 'revgfnff', 'reperc', ex), dict(chg=chg, rundir='runs_m9')))
for (n, a), r in pmap(jobs):
    E[a][n] = r['e'][0] if r['e'] else None; T[a][n] = {k: v[0] * K for k, v in r['terms'].items() if isinstance(v[0], (int, float))}
for a in ARMS:
    if any(v is None for v in E[a].values()): print(a, 'FAILED', [n for n, v in E[a].items() if v is None][:5]); continue
    err = [sum(c * E[a][s] for s, c in zip(r.species, r.coeffs)) * K - r.ref for r in rxs]
    print('IL16 n=16 %-16s MAD %6.2f ME %+7.2f min %+6.1f max %+6.1f' % (a, sum(map(abs, err)) / 16, sum(err) / 16, min(err), max(err)))
print('E_over (kcal/mol) b2: ' + ' '.join('%s %.2f' % (n, T['b2'][n].get('OverCoord', 0)) for n in names if T['b2'][n].get('OverCoord', 0) > 0.5))
def one(tag, path, chg):
    for a, ex in (('b2', []), ('b2_onium_off', ['-gfnff.rev_share_onium_rule', 'false']), ('b0', ['-gfnff.rev_preset', 'b0'])):
        r = run(f'{tag}/{a}', read_frames(path)[:1], 'revgfnff', 'reperc', ex, chg=chg, rundir='runs_m9')
        print(tag, a, 'E_over %.2f Bond %.1f' % (r['terms'].get('OverCoord', [0])[0] * K, r['terms'].get('Bond', [0])[0] * K) if r['e'] else 'FAILED')
def chg(d): return int(open(d + '/.CHRG').read().strip()) if os.path.exists(d + '/.CHRG') else 0
for t in ('AB', 'B'):
    d = ROOT + f'/test_cases/s30lci_test_set/24/{t}'; f = [x for x in os.listdir(d) if x.endswith('.xyz')]; print(t, os.listdir(d)[:6])
    if f: one(f'S30LCI24_{t}', d + '/' + f[0], chg(d))
d = ROOT + '/test_cases/MOR41-testset/PR17'; one('PR17', d + '/mol.xyz', chg(d))
d = str(G.TESTSET / G.structure_dir('PArel') / 'sugar2'); one('PArel_sugar2', d + '/struc.xyz', chg(d))
