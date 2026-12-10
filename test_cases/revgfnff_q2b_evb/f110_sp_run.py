#!/usr/bin/env python3
# Claude Generated (Dec 10, 2026, RWP-Q F1.10 stage A'). Runner only: one curcuma -sp per unique structure (ion and neutral
# of the 64 pairs of f14_species_table.json), b2 (= -method revgfnff, preset default), release_m, fresh directory per structure
# (no topo.json reuse), -verbosity 3 (superset of the verbosity-2 decomposition table; prints the Phase-2 A matrix and RHS for
# <= 10 atoms, needed for the Coulomb split of reactant_decomposition.py) and -gfnff.dump_charges true. Logs stay in
# f110_sp/<job>/out.log; the evaluation is in f110_esp_followup.py. Status: AI-generated, machine-run, not reviewed.
# usage: systemd-run --user --scope -p MemoryMax=8G python3 f110_sp_run.py [--workers 4]
import os, json, argparse, subprocess, shutil
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
Q0 = os.path.abspath(f'{HERE}/../../../_q0_orca')
BIN = os.path.abspath(f'{HERE}/../../release_m/curcuma')
OUT = f'{HERE}/f110_sp'


def job(t):
    jid, charge = t
    d = f'{OUT}/{jid}'
    if os.path.exists(d): shutil.rmtree(d)
    os.makedirs(d)
    g = json.load(open(f'{Q0}/jobs/{jid}/result.json'))['geometry']
    open(f'{d}/s.xyz', 'w').write(f'{len(g)}\n\n' + ''.join(f'{a} {x:.10f} {y:.10f} {z:.10f}\n' for a, x, y, z in g))
    with open(f'{d}/out.log', 'w') as fo:
        p = subprocess.run([BIN, '-sp', 's.xyz', '-method', 'revgfnff', '-charge', str(charge), '-no_bmt', '-threads', '1',
                            '-verbosity', '3', '-gfnff.dump_charges', 'true'], cwd=d, stdout=fo, stderr=subprocess.STDOUT, timeout=900)
    return jid, p.returncode


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--workers', type=int, default=4); a = ap.parse_args()
    sp = json.load(open(f'{HERE}/f14_species_table.json'))['species']
    todo = {}
    for s in sp:
        todo[s['ion_job']] = s['charge']; todo.setdefault(s['neutral_job'], 0)
    os.makedirs(OUT, exist_ok=True)
    md5 = subprocess.run(['md5sum', BIN], capture_output=True, text=True).stdout.split()[0]
    with ThreadPoolExecutor(a.workers) as ex:
        rc = dict(ex.map(job, sorted(todo.items())))
    json.dump({'binary': BIN, 'md5': md5, 'n_structures': len(todo), 'returncodes': rc, 'charges': todo},
              open(f'{OUT}/manifest.json', 'w'), indent=1)
    print(f'{len(todo)} structures, md5 {md5}, nonzero rc: {[k for k, v in rc.items() if v != 0]}')


main()
