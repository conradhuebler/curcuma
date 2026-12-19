#!/usr/bin/env python3
# M1: 8 ORCA paths (188 frames, r2SCAN-3c, n=1 per path) with the current binary. Output m1.json
import sys, json; from fe import *
K5 = ROOT + '/test_cases/revgfnff_caffeine_react/5k'
CHG = {'ch4': 0, 'cpH': 0, 'A1': 0, 'A2': 0, 'A3b': 0, 'B': 1, 'B2': 1, 'C': 0}
SCANS = {s: (f'{K5}/runs/{s}/rev_react/f.xyz', f'{K5}/{s}.json', c) for s, c in CHG.items()}
P = lambda p: ['-gfnff.rev_preset', p]
ARMS = {'gfnff_reperc': ('gfnff', 'reperc', []), 'b2_reperc': ('revgfnff', 'reperc', []), 'b2_react': ('revgfnff', 'react', []),
 'b0_reperc': ('revgfnff', 'reperc', P('b0')), 'b0_react': ('revgfnff', 'react', P('b0')), 'b1s_react': ('revgfnff', 'react', P('b1s')),
 'b1s_reperc': ('revgfnff', 'reperc', P('b1s')),
 'b2_react_r3_0': ('revgfnff', 'react', ['-gfnff.rev_well_strength_ring3', '0']), 'b2_react_r3_153': ('revgfnff', 'react', ['-gfnff.rev_well_strength_ring3', '0.153']),
 'b2_reperc_r3_0': ('revgfnff', 'reperc', ['-gfnff.rev_well_strength_ring3', '0']), 'b2_reperc_r3_153': ('revgfnff', 'reperc', ['-gfnff.rev_well_strength_ring3', '0.153']),
 'b2_react_bo5': ('revgfnff', 'react', ['-gfnff.rev_bo5_center', '2.5']), 'b2_reperc_bo5': ('revgfnff', 'reperc', ['-gfnff.rev_bo5_center', '2.5']),
 'b2_react_skiphoff': ('revgfnff', 'react', ['-gfnff.rev_well_tail_match_skip_h', 'false']),
 'b2_react_valoff': ('revgfnff', 'react', ['-gfnff.rev_bo13_valence', 'false']),
 'b2_react_shareoff': ('revgfnff', 'react', ['-gfnff.rev_valence_share', 'false']),
 'b2_react_pw': ('revgfnff', 'react', ['-gfnff.rev_over_partner_weight', 'true'])}
res = {}
for s, (xyz, dat, chg) in SCANS.items():
    fr = read_frames(xyz)
    jobs = [(a, (f'{s}/{a}', fr, m, mode, ex), dict(chg=chg, rundir='runs_m1')) for a, (m, mode, ex) in ARMS.items()]
    res[s] = dict(pmap(jobs)); old = json.load(open(dat)); res[s]['orca'] = old['orca']; res[s]['old_rev_react'] = old['rev_react']['e']; res[s]['old_gfnff_reperc'] = old['gfnff_reperc']['e']
    res[s]['coord'] = old['coord']
    bad = [a for a in ARMS if res[s][a]['rc'] != 0 or len(res[s][a]['e']) != len(res[s]['orca']) or None in res[s][a]['e']]
    print(s, len(res[s]['orca']), 'bad', bad, flush=True)
json.dump(res, open(HERE + '/m1.json', 'w'))
