# M3: class A/C/S r2SCAN-3c curves (test_cases/revgfnff/ref) with b2, bo5 variants. kcal/mol relative to the frame of lowest reference energy.
import json, sys; from fe import *
REF = ROOT + '/test_cases/revgfnff/ref'
def load(cls, name):
    fr = read_frames(f'{REF}/{cls}/{name}/points.xyz'); en = json.load(open(f'{REF}/{cls}/{name}/energies.json'))
    pts = en['points']; lab = [p['label'] for p in pts]; e = [p['energy_eh'] for p in pts]
    ok = [i for i, x in enumerate(e) if x is not None]
    return [fr[i] for i in ok], [lab[i] for i in ok], [e[i] for i in ok], en['charge']
SYS = [('A', 'h2_H-H_uks'), ('A', 'ch4_C-H_uks'), ('A', 'c2h6_C-C_uks'), ('A', 'h2o_O-H_uks'), ('A', 'nh3_N-H_uks'), ('C', 'h2_H'), ('C', 'ch4_H'), ('C', 'ch4_CH3'), ('C', 'h2o_H'), ('C', 'nh3_H'), ('C', 'hf_H'),
       ('S', 'water_dimer_OO'), ('S', 'ch4_h2o_CO'), ('S', 'nh3_h2o_NO'), ('S', 'hf_dimer_FF')]
ARMS = {'gfnff': ('gfnff', 'reperc', []), 'b2': ('revgfnff', 'reperc', []), 'b2_bo5': ('revgfnff', 'reperc', ['-gfnff.rev_bo5_center', '2.5']),
        'b2_react': ('revgfnff', 'react', []), 'b2_react_bo5': ('revgfnff', 'react', ['-gfnff.rev_bo5_center', '2.5']),
        'b2_pw': ('revgfnff', 'reperc', ['-gfnff.rev_over_partner_weight', 'true']), 'b2_overoff': ('revgfnff', 'reperc', ['-gfnff.rev_over_coord', 'false']),
        'b2_shareoff': ('revgfnff', 'reperc', ['-gfnff.rev_valence_share', 'false'])}
res = {}
for cls, name in SYS:
    fr, lab, e, chg = load(cls, name); imin = e.index(min(e))
    # react/kept order: start at the reference minimum, walk to the far end that is longer (outward)
    order = list(range(imin, -1, -1)) if imin >= len(e) - 1 - imin else list(range(imin, len(e)))
    jobs = []
    for a, (m, mode, ex) in ARMS.items():
        idx = order if mode == 'react' else list(range(len(e)))
        jobs.append((a, (f'{name}/{a}', [fr[i] for i in idx], m, mode, ex), dict(chg=chg, rundir='runs_m3')))
    r = dict(pmap(jobs)); out = {'lab': lab, 'ref': e, 'imin': imin, 'order': order}
    for a in ARMS:
        idx = order if ARMS[a][1] == 'react' else list(range(len(e)))
        out[a] = {'idx': idx, 'e': r[a]['e'], 'terms': r[a]['terms'], 'rc': r[a]['rc']}
    res[name] = out; print(name, len(e), 'imin', imin, [a for a in ARMS if r[a]['rc'] or len(r[a]['e']) != len(out[a]['idx'])], flush=True)
json.dump(res, open(HERE + '/m3.json', 'w'))
