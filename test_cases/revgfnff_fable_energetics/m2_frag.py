# M2: fragment energies at ORCA r2SCAN-3c geometries (5k/frag), kcal/mol, n=1 each
import json; from fe import *
F = ROOT + '/test_cases/revgfnff_caffeine_react/5k/frag'
def rd(p):
    l = open(p).read().splitlines(); n = int(l[0]); return [' '.join(x.split()[:4]) for x in l[2:2 + n]]
ch4 = rd(F + '/rev_mg3_CH4/f.xyz')
GEO = {'CH4': ch4, 'CH3tet': ch4[:4], 'H': ['H 0 0 0'], 'CH3': rd(F + '/rev_mg3_CH3/f.xyz'), 'C2H6': rd(F + '/rev_mg3_C2H6/f.xyz'),
       'CH2s': rd(F + '/rev_mg3_CH2s/f.xyz'), 'CH2t': rd(F + '/rev_mg3_CH2t/f.xyz'), 'H2': rd(F + '/rev_mg3_H2/f.xyz')}
ARMS = {'gfnff': ('gfnff', []), 'b0': ('revgfnff', ['-gfnff.rev_preset', 'b0']), 'b1s': ('revgfnff', ['-gfnff.rev_preset', 'b1s']), 'b2': ('revgfnff', []),
        'b2_gauss': ('revgfnff', ['-gfnff.rev_well_form', 'gauss'])}
out = {}
for a, (m, ex) in ARMS.items():
    E = {}; T = {}
    for n, g in GEO.items():
        r = run(f'{a}_{n}', [[str(len(g)), ''] + g], m, 'reperc', ex, rundir='runs_m2')
        E[n] = r['e'][0] * K; T[n] = {k: v[0] * K for k, v in r['terms'].items() if isinstance(v[0], (int, float))}
    out[a] = dict(E=E, T=T)
    print(f"{a:9s} CH4->CH3+H {E['CH3']+E['H']-E['CH4']:7.2f} (108.3) | CH4->CH3tet+H {E['CH3tet']+E['H']-E['CH4']:7.2f} (115.8) | CH3 tet->planar {E['CH3tet']-E['CH3']:6.2f} (7.5) | "
          f"C2H6->2CH3 {2*E['CH3']-E['C2H6']:7.2f} (89.0) | H2 De {2*E['H']-E['H2']:7.2f} (109.7) | CH4->CH2s+H2 {E['CH2s']+E['H2']-E['CH4']:7.2f} (136.8) | CH4->CH2t+H2 {E['CH2t']+E['H2']-E['CH4']:7.2f} (114) | "
          f"CH3->CH2s+H {E['CH2s']+E['H']-E['CH3']:7.2f} | Bond: CH4 {T['CH4'].get('Bond',0):.1f} CH3 {T['CH3'].get('Bond',0):.1f} CH3tet {T['CH3tet'].get('Bond',0):.1f} C2H6 {T['C2H6'].get('Bond',0):.1f} CH2s {T['CH2s'].get('Bond',0):.1f} H2 {T['H2'].get('Bond',0):.1f} | Coul CH4 {T['CH4'].get('Coulomb',0):.1f} CH3 {T['CH3'].get('Coulomb',0):.1f} CH2s {T['CH2s'].get('Coulomb',0):.1f} C2H6 {T['C2H6'].get('Coulomb',0):.1f} | E(H) {E['H']:.2f}")
json.dump(out, open(HERE + '/m2.json', 'w'))
