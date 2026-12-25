import sys,os,subprocess,re,tempfile,json,math
B="/home/conrad/src/curcuma_branches/revgfnff/curcuma/test_cases/revgfnff_q51/curcuma_release_m"; K=627.5094740631
G="/home/conrad/src/curcuma_branches/revgfnff/curcuma/test_cases/revgfnff_q52/geoms/rezeptor_wasser/"
def rd(p):
    L=open(p).read().split('\n'); n=int(L[0]); return [[l.split()[0]]+[float(x) for x in l.split()[1:4]] for l in L[2:2+n]]
cache=json.load(open("r12cache.json")) if os.path.exists("r12cache.json") else {}
def E(atoms,meth):
    key=meth+"|"+";".join("%s,%.6f,%.6f,%.6f"%tuple(a) for a in atoms)
    import hashlib; key=hashlib.md5(key.encode()).hexdigest()
    if key in cache: return cache[key]
    d=tempfile.mkdtemp(prefix="r12_",dir="w")
    open(d+"/t.xyz","w").write("%d\n\n"%len(atoms)+"".join("%s %.8f %.8f %.8f\n"%tuple(a) for a in atoms))
    o=subprocess.run([B,"-sp","t.xyz","-method",meth,"-verbosity","1","-no_bmt","-threads","1","-gfnff.cache_topology","false"],capture_output=True,text=True,cwd=d).stdout
    o=re.sub(r'\x1b\[[0-9;]*m','',o)
    m=re.search(r'Single Point Energy = (\S+)',o) or re.search(r'Final Energy:\s+([-0-9.]+)',o)
    cache[key]=float(m.group(1)); json.dump(cache,open("r12cache.json","w")); return cache[key]
os.makedirs("w",exist_ok=True)
out={}
for f in ("r12.xyz","r12.opt.xyz"):
    a=rd(G+f); ns=146; rec=a[:ns]; ws=[a[ns+3*i:ns+3+3*i] for i in range(12)]
    allw=[x for w in ws for x in w]
    res={}
    for meth in ("gfn2","gfnff","revgfnff"):
        eR=E(rec,meth); eW=[E(w,meth) for w in ws]
        tot=(E(a,meth)-eR-sum(eW))*K
        ww=(E(allw,meth)-sum(eW))*K
        pair=[(E(rec+w,meth)-eR-ew)*K for w,ew in zip(ws,eW)]
        res[meth]=dict(tot=tot,ww=ww,pair=pair)
    # contacts per water: shortest water-atom ... receptor-atom
    con=[]
    for w in ws:
        best=(9,None)
        for i,x in enumerate(w):
            for j,y in enumerate(rec):
                d=math.dist(x[1:],y[1:])
                if d<best[0]: best=(d,"%s(w)-%s%d"%(x[0],y[0],j+1))
        con.append(best)
    res["contact"]=con; out[f]=res
json.dump(out,open("r12.json","w"),indent=1)
for f,res in out.items():
    print("==",f)
    for m in ("gfn2","gfnff","revgfnff"):
        r=res[m]; print("%-9s tot %8.2f  ww %8.2f  sum pair %8.2f  rest(tot-ww-sumpair) %7.2f"%(m,r["tot"],r["ww"],sum(r["pair"]),r["tot"]-r["ww"]-sum(r["pair"])))
    print("water  contact              gfn2   gfnff   b2    b2-gfn2")
    for i in range(12):
        c=res["contact"][i]; p=[res[m]["pair"][i] for m in ("gfn2","gfnff","revgfnff")]
        print("%2d  %-22s %.2fA  %7.2f %7.2f %7.2f %7.2f"%(i+1,c[1],c[0],p[0],p[1],p[2],p[2]-p[0]))
