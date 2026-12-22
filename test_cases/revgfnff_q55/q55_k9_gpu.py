#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 22, 2026, RWP-Q Q55; AI-generated, machine-run only, not reviewed).
"""Q55 K9: -gpu cuda with -gfnff.frag_charge_counterion true must be a counted CPU fallback with the CPU result.
runs/k9/ holds a copy of the CPU binary and libcurcuma_cuda.so built from this branch (target curcuma_cuda). Per
structure and method: CPU with the switch, GPU with the switch (expected: fallback line, same md5 as CPU), GPU without
the switch (control: the plugin is loaded and used).     usage: python3 q55_k9_gpu.py      -> runs/k9.json"""
import hashlib, json, os, re, shutil, subprocess, tempfile
import q55_lib as L

B = f'{L.RUNS}/k9/curcuma'
man = json.load(open(f'{L.RUNS}/structures.json'))
SW = ['-gfnff.frag_charge_counterion', 'true']
MODES = {'cpu_on': SW, 'gpu_on': SW + ['-gpu', 'cuda'], 'gpu_off': ['-gpu', 'cuda'], 'cpu_off': []}
out = {}
for key in ('pair_Me2EtNHp_Clm', 'hoC_cluster_L8'):
    for method in ('gfnff', 'revgfnff'):
        r = {}
        for mode, extra in MODES.items():
            d = tempfile.mkdtemp(dir=L.RUNS, prefix='_k9')
            shutil.copy(man[key]['file'], f'{d}/s.xyz')
            p = subprocess.run([B, '-sp', 's.xyz', '-method', method, '-charge', str(man[key]['Q']), *extra, '-threads', '1', '-verbosity', '1',
                                '-no_bmt', '-gfnff.cache_topology', 'false', '-dump_gradient', 'g.txt'], cwd=d, capture_output=True, text=True, timeout=1800)
            txt = re.sub(r'\x1b\[[0-9;]*m', '', p.stdout + p.stderr)
            g = open(f'{d}/g.txt').read() if os.path.exists(f'{d}/g.txt') else ''
            m = re.search(r'# energy (\S+) Eh', g)
            r[mode] = dict(rc=p.returncode, md5=hashlib.md5(g.encode()).hexdigest()[:8] if g else None, E=float(m.group(1)) if m else None,
                           lines=[l.strip()[:230] for l in txt.splitlines() if re.search(r'fallback|CPU only|using GPU|using CPU|ABI', l, re.I)][:6])
            shutil.rmtree(d, ignore_errors=True)
        out[f'{key}|{method}'] = r
        print(key, method)
        for mode in MODES: print(f"   {mode:8s} rc {r[mode]['rc']} md5 {r[mode]['md5']} E {r[mode]['E']}  {r[mode]['lines']}")
        print('   gpu_on == cpu_on:', r['gpu_on']['md5'] == r['cpu_on']['md5'], '| gpu_off == cpu_off:', r['gpu_off']['md5'] == r['cpu_off']['md5'],
              '| dE(gpu_off - cpu_off) %.2e Eh' % ((r['gpu_off']['E'] or 0) - (r['cpu_off']['E'] or 0)))
json.dump(out, open(f'{L.RUNS}/k9.json', 'w'), indent=1)
