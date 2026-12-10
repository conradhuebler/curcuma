#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 10, 2026, RWP-Q F1.12 stage C1/C2; AI-generated, machine-run only, not reviewed).
"""Single-point engine for the EEQ-parameter sensitivity/fit of F1.12.

One curcuma -sp per structure and parameter override (release_m, -method revgfnff = preset b2, -threads 1,
-gfnff.cache_topology false, fresh temp directory, -gfnff.dump_charges true), override given inline as
-gfnff.param_json {"tables": {"chi_eeq": {"Z": v}, ...}}.

KNOWN DEFECT OF THE OVERRIDE PATH (found Dec 10, 2026, release_m md5 a8c2bedf, not fixed: no src changes in this task):
chi_eeq, gam_eeq and cnf_eeq overrides reach both EEQ solves (Phase 1 and Phase 2 charges), but the Phase-2 Coulomb
energy terms EN = -q.x and Self = 1/2 sum A_ii q_i^2 are evaluated with the BUILT-IN per-atom values cached in
TopologyInfo::eeq_chi/eeq_gam/eeq_cnf (GFNFF::getEEQParameters reads GFNFFParameters, not the runtime tables;
gfnff_method.cpp:8069 and 2472-2491, 15690). alpha_eeq is consistent (it enters through alpeeq).
Correction applied here (exact for these two per-atom terms, checked on methoxide at verbosity 3 to 1e-6 Eh):
  E_true = E_run + dchi_Z * sum_{i in Z} q_i - dcnf_Z * sum_{i in Z} q_i sqrt(cn_i) + 1/2 dgam_Z * sum_{i in Z} q_i^2
with the Phase-2 charges q and CN of the overridden run (charges_dump_N*.json, last solve).
FIXED Dec 10, 2026 (F1.12 correction, GFNFF::getEEQParameters reads the tables): with a binary built after that fix
corrected() double-counts the override; use rec['E'] directly (docs/REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md).
"""
import hashlib, json, os, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(f'{HERE}/../..')
BIN = f'{REPO}/release_m/curcuma'
sys.path.insert(0, f'{REPO}/scripts')
import gmtkn55_reactions as GR  # noqa: E402

EN = re.compile(r"Single Point Energy\s*=\s*(-?\d+\.\d+)\s*Eh")
ELEMENTS = {'H': 1, 'C': 6, 'N': 7, 'O': 8, 'F': 9, 'P': 15, 'S': 16, 'Cl': 17, 'Br': 35, 'I': 53}
KINDS = ['chi_eeq', 'gam_eeq', 'alpha_eeq', 'cnf_eeq']
SENTINELS = ['AHB21', 'CHB6', 'IL16', 'PA26', 'PArel', 'BH76', 'W4-11', 'S66', 'PCONF21', 'SCONF']
AU2KCAL = 627.5094740631


def default_tables():
    """Built-in EEQ tables parsed from gfnff_par.h (cross-checked against verbosity-3 prints for C, H, O)."""
    t = open(f'{REPO}/src/core/energy_calculators/ff_methods/gfnff_par.h').read()
    out = {}
    for name in KINDS:
        m = re.search(r'static const std::vector<double> ' + name + r' = \{(.*?)\};', t, re.S)
        body = re.sub(r'//.*', '', m.group(1))
        out[name] = [float(x) for x in re.findall(r'[-+]?\d*\.\d+(?:[eE][-+]?\d+)?', body)]
    return out


def bin_md5():
    return hashlib.md5(open(BIN, 'rb').read()).hexdigest()


def pa_structures():
    man = json.load(open(f'{HERE}/f110_sp/manifest.json'))
    return [(f'PA/{j}', f'{HERE}/f110_sp/{j}/s.xyz', q, 0) for j, q in sorted(man['charges'].items())]


def sentinel_structures(sets=SENTINELS):
    out = []
    for s in sets:
        d = GR.TESTSET / GR.structure_dir(s)
        for m in sorted(d.iterdir()):
            if (m / 'struc.xyz').exists():
                q, u = GR.structure_meta(GR.structure_dir(s), m.name)
                out.append((f'{GR.structure_dir(s)}/{m.name}', str(m / 'struc.xyz'), q, u))
    return out


def override_json(ov):
    """ov: {(kind, Z): value} -> param_json string (sorted, so the cache key is stable)."""
    if not ov: return '{}'
    tab = {}
    for (k, z), v in sorted(ov.items()):
        tab.setdefault(k, {})[str(z)] = float(f'{v:.10g}')
    return json.dumps({'tables': tab}, sort_keys=True, separators=(',', ':'))


def run_one(xyz, q, u, pj, tmp):
    d = tempfile.mkdtemp(dir=tmp)
    try:
        shutil.copy(xyz, f'{d}/s.xyz')
        p = subprocess.run([BIN, '-sp', 's.xyz', '-method', 'revgfnff', '-charge', str(q), '-spin', str(u), '-verbosity', '0',
                            '-no_bmt', '-threads', '1', '-gfnff.cache_topology', 'false', '-gfnff.dump_charges', 'true',
                            '-gfnff.param_json', pj], cwd=d, capture_output=True, text=True, timeout=900)
        m = EN.search(p.stdout)
        if not m: return None
        dumps = [f for f in os.listdir(d) if f.startswith('charges_dump_N')]
        sums = {}
        if dumps:
            D = json.load(open(f'{d}/{dumps[0]}'))
            for a in D['atoms']:
                s = sums.setdefault(str(a['Z']), [0.0, 0.0, 0.0])
                s[0] += a['q_phase2']; s[1] += a['q_phase2'] ** 2; s[2] += a['q_phase2'] * max(a['cn'], 0.0) ** 0.5
        return {'E': float(m.group(1)), 'sums': sums, 'ndump': len(dumps)}
    except subprocess.TimeoutExpired:
        return None
    finally:
        shutil.rmtree(d, ignore_errors=True)


def corrected(rec, ov, base):
    """E_true in Eh from a run record, the override and the default tables (see module docstring)."""
    if rec is None: return None
    E = rec['E']
    for (k, z), v in ov.items():
        if k == 'alpha_eeq': continue
        s = rec['sums'].get(str(z))
        if s is None: continue
        dv = v - base[k][z - 1]
        if k == 'chi_eeq': E += dv * s[0]
        elif k == 'gam_eeq': E += 0.5 * dv * s[1]
        elif k == 'cnf_eeq': E -= dv * s[2]
    return E


class Engine:
    def __init__(self, cache_path, jobs=4):
        self.cache_path = cache_path; self.jobs = jobs
        self.cache = json.load(open(cache_path)) if os.path.exists(cache_path) else {}
        self.md5 = bin_md5()[:12]
        self.tmp = os.path.join(os.path.dirname(cache_path), '_tmp'); os.makedirs(self.tmp, exist_ok=True)

    def key(self, sid, pj): return f'{sid}|{pj}|{self.md5}'

    def run(self, structs, ovs, flush_every=400):
        """structs: list of (id, xyz, q, u); ovs: list of override dicts. Returns {pj: {id: record}}."""
        todo = []
        for ov in ovs:
            pj = override_json(ov)
            for s in structs:
                if self.key(s[0], pj) not in self.cache: todo.append((s, pj))
        print(f'  engine: {len(todo)} single points to run ({len(structs)} structures x {len(ovs)} overrides)', flush=True)
        with ThreadPoolExecutor(self.jobs) as ex:
            for j, ((s, pj), r) in enumerate(zip(todo, ex.map(lambda t: run_one(t[0][1], t[0][2], t[0][3], t[1], self.tmp), todo))):
                self.cache[self.key(s[0], pj)] = r
                if j % flush_every == flush_every - 1:
                    self.save(); print(f'  engine: {j + 1}/{len(todo)}', flush=True)
        self.save()
        return {override_json(ov): {s[0]: self.cache[self.key(s[0], override_json(ov))] for s in structs} for ov in ovs}

    def save(self):
        tmp = self.cache_path + '.tmp'; json.dump(self.cache, open(tmp, 'w')); os.replace(tmp, self.cache_path)
