# Claude Generated: Q52 interaction energies with a given binary; python3 run.py <method> <out.csv>
import sys,os,subprocess,re,glob,tempfile
B="/home/conrad/src/curcuma_branches/revgfnff/curcuma/test_cases/revgfnff_q51/curcuma_release_m"; K=627.5094740631
G=os.path.join(os.path.dirname(os.path.abspath(__file__)),"geoms")
meth=sys.argv[1]; out=sys.argv[2]
def rd(p):
    L=open(p).read().split('\n'); n=int(L[0]); return [[l.split()[0]]+[float(x) for x in l.split()[1:4]] for l in L[2:2+n]]
cache={}
def E(atoms):
    key=tuple((a[0],round(a[1],6),round(a[2],6),round(a[3],6)) for a in atoms)
    if key in cache: return cache[key]
    d=tempfile.mkdtemp(prefix="q52_",dir=os.environ.get("Q52TMP","/tmp"))
    open(d+"/t.xyz","w").write("%d\n\n"%len(atoms)+"".join("%s %.8f %.8f %.8f\n"%tuple(a) for a in atoms))
    o=subprocess.run([B,"-sp","t.xyz","-method",meth,"-verbosity","1","-no_bmt","-threads","4"],capture_output=True,text=True,cwd=d).stdout
    o=re.sub(r'\x1b\[[0-9;]*m','',o)
    m=re.search(r'Single Point Energy = (\S+)',o) or re.search(r'Final Energy:\s+([-0-9.]+)',o)
    cache[key]=float(m.group(1)); return cache[key]
sets=[("wassercluster","w2.opt.xyz",0)]+[("wassercluster","c%d.opt.xyz"%k,0) for k in (2,3,4,5,6,8,10,13)]
sets+=[("zucker_wasser","s%d.opt.xyz"%k,27) for k in (1,2,4,6,8,12)]
sets+=[("rezeptor_wasser",f,146) for f in ("r2.opt.xyz","r6.opt.xyz","r12.opt.xyz","r12.xyz")]
for f in sorted(glob.glob(G+"/n_akzeptor_dimere/*.xyz")): sets.append(("n_akzeptor_dimere",os.path.basename(f),-1))
w=open(out,"w"); w.write("set,file,natoms,solute_atoms,n_waters,E_Eh,Eint_kcal\n")
for s,f,ns in sets:
    a=rd(os.path.join(G,s,f))
    if ns<0: ns=len(a)-3
    k=(len(a)-ns)//3
    parts=([a[:ns]] if ns else [])+[a[ns+3*i:ns+3+3*i] for i in range(k)]
    tot=E(a); ei=(tot-sum(E(p) for p in parts))*K
    w.write("%s,%s,%d,%d,%d,%.8f,%.2f\n"%(s,f,len(a),ns,k,tot,ei)); w.flush()
