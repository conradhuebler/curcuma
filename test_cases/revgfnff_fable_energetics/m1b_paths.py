#!/usr/bin/env python3
# M1: 8 ORCA paths (188 frames, r2SCAN-3c, n=1 per path) with the current binary. Output m1.json
import sys, json; from fe import *
K5 = ROOT + '/test_cases/revgfnff_caffeine_react/5k'
CHG = {'ch4': 0, 'cpH': 0, 'A1': 0, 'A2': 0, 'A3b': 0, 'B': 1, 'B2': 1, 'C': 0}
SCANS = {s: (f'{K5}/runs/{s}/rev_react/f.xyz', f'{K5}/{s}.json', c) for s, c in CHG.items()}
P = lambda p: ['-gfnff.rev_preset', p]
ARMS = {'b2_reperc_pi040': ('revgfnff', 'reperc', ['-gfnff.rev_well_strength_pi', '0.40']), 'b2_reperc_ring4_0': ('revgfnff', 'reperc', ['-gfnff.rev_well_strength_ring4', '0']),
 'b2_reperc_skiphoff': ('revgfnff', 'reperc', ['-gfnff.rev_well_tail_match_skip_h', 'false']), 'b2_reperc_pi0': ('revgfnff', 'reperc', ['-gfnff.rev_well_strength_pi', '0.0']),
 'b2_reperc_ionic0': ('revgfnff', 'reperc', ['-gfnff.rev_well_strength_ionic', '0']), 'b2_reperc_gauss': ('revgfnff', 'reperc', ['-gfnff.rev_well_form', 'gauss']),
 'b2_reperc_sigmapi': ('revgfnff', 'reperc', ['-gfnff.rev_well_form', 'sigmapi']), 'b2_reperc_shareoff': ('revgfnff', 'reperc', ['-gfnff.rev_valence_share', 'false'])}
res = {}
for s, (xyz, dat, chg) in SCANS.items():
    fr = read_frames(xyz)
    jobs = [(a, (f'{s}/{a}', fr, m, mode, ex), dict(chg=chg, rundir='runs_m1b')) for a, (m, mode, ex) in ARMS.items()]
    res[s] = dict(pmap(jobs)); old = json.load(open(dat)); res[s]['orca'] = old['orca']; res[s]['old_rev_react'] = old['rev_react']['e']; res[s]['old_gfnff_reperc'] = old['gfnff_reperc']['e']
    res[s]['coord'] = old['coord']
    bad = [a for a in ARMS if res[s][a]['rc'] != 0 or len(res[s][a]['e']) != len(res[s]['orca']) or None in res[s][a]['e']]
    print(s, len(res[s]['orca']), 'bad', bad, flush=True)
json.dump(res, open(HERE + '/m1b.json', 'w'))
