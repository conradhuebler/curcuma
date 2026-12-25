"""H3 runner (Claude generated): GFN2 opt, GFN2/B/T single points. Usage: python3 run.py"""
import subprocess, re, json, os, shutil, glob, time
from concurrent.futures import ThreadPoolExecutor
BIN=os.path.abspath('bin/curcuma'); HERE=os.path.abspath('.')
def run(args,cwd,timeout=3600):
    t=time.time()
    p=subprocess.run([BIN]+args+['-no_bmt','-threads','1','-charge','0','-spin','0','-gfnff.cache_topology','false'],cwd=cwd,capture_output=True,text=True,timeout=timeout)
    return p.stdout+p.stderr, time.time()-t
def species(name):
    wd=f'{HERE}/w/{name}'; os.makedirs(wd,exist_ok=True)
    src=f'{HERE}/g/{name}.xyz'; shutil.copy(src,f'{wd}/in.xyz')
    r={'name':name}
    try:
        out,t=run(['-opt','in.xyz','-method','gfn2','-verbosity','1'],wd); r['t_opt']=t
        rows=re.findall(r'^\s+(\d+)\s+(-?\d+\.\d+)\s+(-?[\d.]+)\s+([\d.]+)\s+([\d.e+-]+)\s+[\d.]+\s*$',out,re.M)
        r['steps']=int(rows[-1][0]) if rows else None; r['gnorm']=float(rows[-1][4]) if rows else None
        r['warn']=[l.strip()[:160] for l in out.splitlines() if re.search(r'warn|error|fail|not converged|nan',l,re.I) and 'CITE' not in l][:5]
        if not os.path.exists(f'{wd}/in.opt.xyz'): r['err']='no opt file'; return r
        shutil.copy(f'{wd}/in.opt.xyz',f'{HERE}/g/opt_{name}.xyz')
        for arm,fl in [('gfn2',['-method','gfn2']),('B',['-method','revgfnff']),('T',['-method','revgfnff','-gfnff.rev_tm_x_depth','46.5'])]:
            out,t=run(['-sp','in.opt.xyz']+fl+['-verbosity','0'],wd)
            m=re.search(r'Single Point Energy\s*=\s*(-?\d+\.\d+)\s*Eh',out)
            r[arm]=float(m.group(1)) if m else None
            if not m: r.setdefault('sp_err',[]).append((arm,out.strip()[-200:]))
            w=[l.strip()[:160] for l in out.splitlines() if re.search(r'warn|error|nan',l,re.I) and 'CITE' not in l][:3]
            if w: r.setdefault('sp_warn',{})[arm]=w
    except Exception as e: r['err']=repr(e)
    shutil.rmtree(wd,ignore_errors=True)
    return r
names=[os.path.basename(f)[:-4] for f in sorted(glob.glob('g/R*_*.xyz'))+sorted(glob.glob('g/sub_*.xyz'))]
names=[n for n in names if not n.startswith('opt_')]
with ThreadPoolExecutor(16) as ex: res=list(ex.map(species,names))
json.dump(res,open('species.json','w'),indent=1)
print(len(res),'done; errors:',[r['name'] for r in res if 'err' in r])
