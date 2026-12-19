# M8: (i) H3O / NH4 radical inside a closed-shell SYSTEM (partner H atom 6 A away): does the onium rule (component odd electron count) bind the extra H? (ii) scan b with soft fragment charge; (iii) IL16 with ionpairs variants
import json, sys; from fe import *
KJ = 2625.4996
h3o = ['O 0 0 0', 'H 0.9300 0 0.3200', 'H -0.4650 0.8054 0.3200', 'H -0.4650 -0.8054 0.3200']
import math
s = 1.03 / math.sqrt(3); nh4 = ['N 0 0 0'] + [f'H {a*s:.5f} {b*s:.5f} {c*s:.5f}' for a, b, c in ((1,1,1),(-1,-1,1),(-1,1,-1),(1,-1,-1))]
def sp(tag, g, ex, chg=0, m='revgfnff'):
    r = run(tag, [[str(len(g)), ''] + g], m, 'reperc', ex, chg=chg, rundir='runs_m8'); return r['e'][0] * K, {k: v[0] * K for k, v in r['terms'].items() if isinstance(v[0], (int, float))}
for name, full in (('H3O', h3o), ('NH4', nh4)):
    for a, ex in (('b2', []), ('b2_onium_off', ['-gfnff.rev_share_onium_rule', 'false'])):
        eA, tA = sp(f'{name}/{a}_A', full + ['H 0 0 -6.0'], ex)                      # XH_{n+1} ... H  (closed-shell system, two odd components)
        eB, tB = sp(f'{name}/{a}_B', full[:-1] + ['H 0 0 -6.0', 'H 6.0 6.0 0'], ex)   # XH_n + 2 H
        print(f'{name} {a:13s} [XH_n+1 + H] -> [XH_n + 2 H]: dE {eB - eA:7.1f} kcal/mol | Bond {tB.get("Bond",0)-tA.get("Bond",0):7.1f} OverCoord(A) {tA.get("OverCoord",0):6.1f} Coulomb {tB.get("Coulomb",0)-tA.get("Coulomb",0):6.1f}')
m6 = json.load(open(HERE + '/m6.json')); d = m6['b_PT_NH_O']; fr = read_frames(HERE + '/runs_m6/b_PT_NH_O/b2/f.xyz')
IP = ['-gfnff.charge_groups', 'ionpairs']; CSR = ['-gfnff.rev_charge_state_ref', 'true']
A2 = {'ip_csr': IP + CSR, 'ip_csr_softall_heavy': IP + CSR + ['-gfnff.rev_frag_soft_scope', 'all'], 'ip_csr_softall_all': IP + CSR + ['-gfnff.rev_frag_soft_scope', 'all', '-gfnff.rev_frag_soft_pairs', 'all'],
      'ip_csr_soft_c0_5': IP + CSR + ['-gfnff.rev_frag_soft_scope', 'all', '-gfnff.rev_frag_soft_pairs', 'all', '-gfnff.rev_frag_soft_c0', '5'], 'ip_csr_q2': IP + CSR + ['-gfnff.ion_q2_k', '2.74'],
      'softall_all': ['-gfnff.rev_frag_soft_scope', 'all', '-gfnff.rev_frag_soft_pairs', 'all']}
res = dict(pmap([(a, (f'b/{a}', fr, 'revgfnff', 'reperc', ex), dict(chg=0, rundir='runs_m8')) for a, ex in A2.items()]))
print('scan b kJ/mol: pts ref | ' + ' '.join(A2))
for i, p in enumerate(d['pts']):
    if i >= 9: print('%7s %6.0f | ' % (p, (d['ref'][i] - d['ref'][0]) * KJ) + ' '.join('%6.0f' % ((res[a]['e'][i] - res[a]['e'][0]) * KJ) if len(res[a]['e']) > i else 'fail' for a in A2))
