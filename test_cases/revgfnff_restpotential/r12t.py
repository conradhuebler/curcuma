import subprocess,re,os,json,tempfile
import numpy as np
B="/home/conrad/src/curcuma_branches/revgfnff/curcuma/test_cases/revgfnff_q51/curcuma_release_m"; K=627.5094740631
G="/home/conrad/src/curcuma_branches/revgfnff/curcuma/test_cases/revgfnff_q52/geoms/rezeptor_wasser/"
def rd(p):
    L=open(p).read().split('\n'); n=int(L[0]); return L[2:2+n]
def T(lines):
    d=tempfile.mkdtemp(prefix="t_",dir="w"); open(d+"/t.xyz","w").write("%d\n\n"%len(lines)+"\n".join(lines)+"\n")
    o=subprocess.run([B,"-sp","t.xyz","-method","revgfnff","-verbosity","2","-no_bmt","-threads","1","-gfnff.cache_topology","false"],capture_output=True,text=True,cwd=d).stdout
    o=re.sub(r'\x1b\[[0-9;]*m','',o)
    r={m.group(1).strip():float(m.group(2)) for m in re.finditer(r'\[RESULT\]\s{2}([A-Za-z\- ()]+?)\s+([+-]\d+\.\d{6,})\s',o)}
    r["TOTAL"]=float(re.search(r'Single Point Energy = (\S+)',o).group(1)); return r
pairs=json.load(open("r12.json")); res={}
for f in ("r12.xyz","r12.opt.xyz"):
    a=rd(G+f); rec=a[:146]; tr=T(rec); rows=[]
    for i in range(12):
        w=a[146+3*i:149+3*i]; tw=T(w); tc=T(rec+w)
        rows.append({k:(tc.get(k,0)-tr.get(k,0)-tw.get(k,0))*K for k in tc})
    res[f]=rows
    keys=[k for k in rows[0] if any(abs(r[k])>0.05 for r in rows)]
    print("==",f); print("w   gap   "+" ".join("%10s"%k[:10] for k in keys))
    for i,r in enumerate(rows):
        g=pairs[f]["revgfnff"]["pair"][i]-pairs[f]["gfn2"]["pair"][i]
        print("%2d %+6.2f "%(i+1,g)+" ".join("%+10.2f"%r[k] for k in keys))
    print("sum       "+" ".join("%+10.2f"%sum(r[k] for r in rows) for k in keys))
    g=np.array([pairs[f]["revgfnff"]["pair"][i]-pairs[f]["gfn2"]["pair"][i] for i in range(12)])
    for k in keys:
        v=np.array([r[k] for r in rows]); 
        if v.std()>0: print("  corr(gap,%s)=%.2f"%(k,np.corrcoef(g,v)[0,1]))
json.dump(res,open("r12t.json","w"),indent=1)
