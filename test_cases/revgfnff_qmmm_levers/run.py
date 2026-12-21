# Claude Generated: run gfnff / revgfnff / gfn2 single points, collect total and FF components (kcal/mol)
import subprocess, os, re, json, glob, shutil
B=__import__("os").environ.get("CURCUMA","../revgfnff_q50/curcuma_q50")
comps=['Dispersion','Repulsion (bonded)','Repulsion (nonbond)','Coulomb','H-bonds','X-bonds','OverCoord','Bond','Angle','HB coop','HB qassist','hbcoop','hbq']
res={}
files=sorted(glob.glob('*.xyz'))
for f in files:
  for m in ['gfnff','revgfnff','gfn2']:
    d=f'run_{m}_{f[:-4]}'; os.makedirs(d,exist_ok=True); shutil.copy(f,d)
    out=subprocess.run([B,'-sp',f,'-method',m,'-verbosity','2','-threads','1','-no_bmt','-gfnff.cache_topology','false'],cwd=d,capture_output=True,text=True).stdout
    out=re.sub(r'\x1b\[[0-9;]*m','',out)
    e=re.findall(r'Single Point Energy = (-?\d+\.\d+)',out)
    r={'E':float(e[-1]) if e else None}
    for line in out.splitlines():
      mm=re.match(r'\[RESULT\]\s+(.+?)\s+([+-]\d+\.\d+)\s',line)
      if mm and not line.strip().startswith('[RESULT]    case'): r[mm.group(1).strip()]=float(mm.group(2))
    res[f'{m}/{f[:-4]}']=r
json.dump(res,open('res.json','w'),indent=1)
print(len(res))
