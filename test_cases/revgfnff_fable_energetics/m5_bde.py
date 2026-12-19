# M5: rigid X-H / X-Y bond breaking from the class-A reference minimum frame: fragments = the two connected parts of the far-end frame, evaluated separately.
import json; from fe import *
REF = ROOT + '/test_cases/revgfnff/ref/A'
SY = ['h2_H-H', 'ch4_C-H', 'c2h6_C-C', 'h2o_O-H', 'nh3_N-H', 'hf_H-F', 'hcl_H-Cl', 'ch3oh_HO-H', 'hcn_HC-H', 'ch3nh2_C-N', 'ch3oh_C-O', 'ch3f_C-F', 'ch3cl_C-Cl', 'h2o2_O-O', 'n2h4_N-N', 'f2_F-F', 'cl2_Cl-Cl']
import math
def split(frame):  # two fragments by distance connectivity (1.3 x simple radii)
    at = [l.split() for l in frame[2:]]; xyz = [(a[0], float(a[1]), float(a[2]), float(a[3])) for a in at]
    rc = {'H': 0.35, 'C': 0.77, 'N': 0.72, 'O': 0.70, 'F': 0.68, 'Cl': 1.02}
    n = len(xyz); comp = list(range(n))
    def find(i):
        while comp[i] != i: i = comp[i]
        return i
    for i in range(n):
        for j in range(i):
            if math.dist(xyz[i][1:], xyz[j][1:]) < 1.3 * (rc[xyz[i][0]] + rc[xyz[j][0]]): comp[find(i)] = find(j)
    groups = {}
    for i in range(n): groups.setdefault(find(i), []).append(i)
    return [[frame[2 + i] for i in g] for g in groups.values()]
out = {}
for s in SY:
    name = s + '_uks'; fr = read_frames(f'{REF}/{name}/points.xyz'); en = json.load(open(f'{REF}/{name}/energies.json'))['points']
    e = [p['energy_eh'] for p in en]; i0 = e.index(min(e)); refD = (e[0] - e[i0]) * K
    frags = split(fr[0]); assert len(frags) == 2, (s, len(frags))
    row = {'ref_rigid': refD}
    for a, (m, ex) in {'gfnff': ('gfnff', []), 'b2': ('revgfnff', []), 'b0': ('revgfnff', ['-gfnff.rev_preset', 'b0'])}.items():
        rm = run(f'{s}/{a}_mol', [fr[i0]], m, 'reperc', ex, rundir='runs_m5'); tot = -rm['e'][0]; bond = -rm['terms'].get('Bond', [0])[0]; rest = {}
        for k, g in enumerate(frags):
            rf = run(f'{s}/{a}_f{k}', [[str(len(g)), ''] + g], m, 'reperc', ex, rundir='runs_m5'); tot += rf['e'][0]; bond += rf['terms'].get('Bond', [0])[0]
        row[a] = tot * K; row[a + '_bond'] = bond * K
        # frozen topology: far-end frame with the topology of the minimum frame -> remaining wells not re-parametrised
        rk = run(f'{s}/{a}_keep', [fr[i0], fr[0]], m, 'const', ex, rundir='runs_m5')
        row[a + '_keepbond'] = (rk['terms']['Bond'][1] - rk['terms']['Bond'][0]) * K
    out[s] = row
    print('%-12s ref starr %6.1f | gfnff %6.1f (Bond %6.1f, gebrochener Well allein %6.1f, Reparam %+6.1f) | b2 %6.1f (Bond %6.1f, Well %6.1f, Reparam %+6.1f) | b0 %6.1f (Well %6.1f, Reparam %+6.1f)' % (
        s, refD, row['gfnff'], row['gfnff_bond'], row['gfnff_keepbond'], row['gfnff_bond'] - row['gfnff_keepbond'], row['b2'], row['b2_bond'], row['b2_keepbond'], row['b2_bond'] - row['b2_keepbond'], row['b0'], row['b0_keepbond'], row['b0_bond'] - row['b0_keepbond']))
json.dump(out, open(HERE + '/m5.json', 'w'))
