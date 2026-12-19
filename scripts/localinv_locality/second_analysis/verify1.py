from common import *
# (1) all dumps: pattern r<R, count
n=0; worst=0; 
for tag in ("m1","m2"):
    for d in sorted(glob.glob(f"{RUNS}/{tag}/*__li*")):
        if not os.path.exists(d+"/dump.Gval"): print("no G:", d); continue
        meta,X,G=loadGX(d+"/dump"); coo=G.tocoo()
        r=np.linalg.norm(X[coo.row]-X[coo.col],axis=1); worst=max(worst,r.max()/meta["radius_bohr"]); n+=1
        asym=abs(G-G.T).max()
        if asym>0: print("asym",d,asym)
print("dumps with G:",n,"max r/R:",repr(worst))
# (7) stderr iteration counts versus doc table, sample
RE=re.compile(r"PPCG N=(\d+) nfrag=(\d+) iters=(\d+) converged=(\d).*?(?:precond=(\w+))?")
for tag,nm in [("m1","waterbox_14__li8-10"),("m1","graphene_30__li8-10"),("m1","diamond_22__li10-12"),("m1","diamond_22__li8-10"),("m2","peo7320__li8-10"),("m2","chain1410__li8-10"),("m2","urea6200__li8-10"),("m2","urea6200__diag"),("m2","pdma108_q2__li8-10"),("m2","pt7__li8-10")]:
    d=f"{RUNS}/{tag}/{nm}"
    L=[l.strip() for l in open(d+"/stderr.txt") if l.startswith("PPCG")]
    w=[l for l in open(d+"/stdout.txt") if "precondition" in l]
    print(nm, [re.search(r"iters=(\d+)",l).group(1)+("/"+re.search(r"precond=(\w+)",l).group(1) if "precond" in l else "") for l in L], "warn:",len(w), (re.sub(r"\x1b\[[0-9;]*m","",w[0]).strip()[:140] if w else ""))
# charge check for pdma108_q2
m,A,X,f,b,G=load(f"{RUNS}/m2/pdma108_q2__li8-10/dump"); print("pdma108_q2 qfrag:",m["qfrag"])
m,A,X,f,b,G=load(f"{RUNS}/m2/pdw182__li8-10/dump"); print("pdw182 qfrag:",m["qfrag"])
