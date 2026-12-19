# M7: (i) neutral hypervalent radicals H3O., NH4., CH3OH2. vs cations: binding of the extra H with onium rule on/off; (ii) PT scan b and deep frames with charge_groups ionpairs / charge_state_ref; (iii) meoh2 onset frames with b2 sub-switches
import json; from fe import *
KJ = 2625.4996
m6 = json.load(open(HERE + '/m6.json'))
def geo(path): return read_frames(path)[0]
# (i) geometries: H3O+ from scan b last point (O with 3 H), NH4 built tetrahedral 1.03 A, fragments by deleting one H
import math
def tet(c, x, r):
    s = r / math.sqrt(3); pts = [(s, s, s), (-s, -s, s), (-s, s, -s), (s, -s, -s)]
    return [f'{c} 0 0 0'] + [f'{x} {a:.6f} {b:.6f} {cc:.6f}' for a, b, cc in pts]
nh4 = tet('N', 'H', 1.03); h3o = ['O 0 0 0', 'H 0.9300 0 0.3200', 'H -0.4650 0.8054 0.3200', 'H -0.4650 -0.8054 0.3200']
SY = {'NH4': (nh4, nh4[:4]), 'H3O': (h3o, h3o[:3])}
ARM = {'gfnff': ('gfnff', []), 'b2': ('revgfnff', []), 'b2_onium_off': ('revgfnff', ['-gfnff.rev_share_onium_rule', 'false'])}
def sp(tag, g, m, ex, chg): 
    r = run(tag, [[str(len(g)), ''] + g], m, 'reperc', ex, chg=chg, rundir='runs_m7'); return r['e'][0] * K, {k: v[0] * K for k, v in r['terms'].items() if isinstance(v[0], (int, float))}
for s, (full, frag) in SY.items():
    for a, (m, ex) in ARM.items():
        eH = sp(f'{s}/{a}_H', ['H 0 0 0'], m, ex, 0)[0]
        e0, t0 = sp(f'{s}/{a}_rad', full, m, ex, 0); ef, tf = sp(f'{s}/{a}_frag', frag, m, ex, 0); ec, tc = sp(f'{s}/{a}_cat', full, m, ex, 1)
        print(f'{s:4s} {a:13s} neutral XH_n+1 -> XH_n + H: {ef + eH - e0:7.1f} kcal/mol (Bond {tf.get("Bond",0)-t0.get("Bond",0):7.1f}, OverCoord {-t0.get("OverCoord",0):6.1f}) | Kation: Bond {tc.get("Bond",0):8.1f} OverCoord {tc.get("OverCoord",0):5.1f}; neutral: Bond {t0.get("Bond",0):8.1f}')
# (ii)
A2 = {'b2': [], 'b2_ionpairs': ['-gfnff.charge_groups', 'ionpairs'], 'b2_csr': ['-gfnff.rev_charge_state_ref', 'true'], 'b2_ionpairs_csr': ['-gfnff.charge_groups', 'ionpairs', '-gfnff.rev_charge_state_ref', 'true'],
      'b2_ionpairs_q2': ['-gfnff.charge_groups', 'ionpairs', '-gfnff.ion_q2_k', '2.74'], 'b2_h_first_off': ['-gfnff.rev_share_h_first', 'false'], 'b1s': ['-gfnff.rev_preset', 'b1s'], 'b2_mixring0': ['-gfnff.rev_well_mixed_hb_min_ring', '0'],
      'b2_ionic0': ['-gfnff.rev_well_strength_ionic', '0'], 'b2_hscope': ['-gfnff.rev_h_scope', 'true'], 'b2_pairval': ['-gfnff.rev_pair_validity', 'true']}
fr = read_frames(HERE + '/runs_m6/b_PT_NH_O/b2/f.xyz'); d = m6['b_PT_NH_O']
res = dict(pmap([(a, (f'b/{a}', fr, 'revgfnff', 'reperc', ex), dict(chg=0, rundir='runs_m7')) for a, ex in A2.items()]))
print('scan b (kJ/mol rel. Punkt 0): pts ref | ' + ' '.join(A2))
for i, p in enumerate(d['pts']):
    if i in (0, 2, 3, 9, 10, 11, 12): print('%7s %6.0f | ' % (p, (d['ref'][i] - d['ref'][0]) * KJ) + ' '.join('%6.0f' % ((res[a]['e'][i] - res[a]['e'][0]) * KJ) if res[a]['e'] else 'fail' for a in A2))
keys = m6['frames']['keys']; ref = m6['frames']['ref']
print('frames (kJ/mol rel. fr0): ' + ' '.join(A2))
for k in ('meoh2_r2_fr274', 'meoh2_r1_fr211', 'meoh2_r2_fr1848', 'meoh2_r1_fr1514', 'nh3_h2o_fr988'):
    k0 = k.rsplit('_', 1)[0] + '_fr0'; line = '%-17s ref %6.0f | ' % (k, (ref[keys.index(k)] - ref[keys.index(k0)]) * KJ)
    for a, ex in A2.items():
        e = [run(f'fr/{kk}/{a}', [geo(f'{HERE}/runs_m6/frames/{kk}/b2/f.xyz')], 'revgfnff', 'reperc', ex, rundir='runs_m7')['e'] for kk in (k0, k)]
        line += ('%6.0f ' % ((e[1][0] - e[0][0]) * KJ)) if e[0] and e[1] else '  fail '
    print(line)
