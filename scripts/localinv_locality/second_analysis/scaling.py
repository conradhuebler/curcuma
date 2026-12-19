import json, glob, os, numpy as np
D="/home/conrad/src/claude_curcuma/localinv_runs/analysis"
def get(tag,nm,var):
    p=f"{D}/{tag}_{nm}__{var}.json"
    return json.load(open(p)) if os.path.exists(p) else None
its={}
for tag in ("m1","m2"):
    for l in open(f"/home/conrad/src/claude_curcuma/localinv_runs/{tag}/results.jsonl"):
        r=json.loads(l); its[(r["name"],r["variant"])]=(r["iters"],r["fallback_warnings"])
def fam(names,var,dim):
    rows=[]
    for nm in names:
        a=get("m1",nm,var)
        if not a: continue
        k=a.get("kappa_li"); rk=a.get("ritz_kappa_li"); kd=(a["spec_diag"][1]/a["spec_diag"][0]) if a.get("spec_diag") else None
        rkd=a.get("ritz_kappa_diag")
        rows.append((a["N"],k,rk,kd,rkd,its[(nm,var)][0],its[(nm,"diag")][0],a.get("spec_li"),a.get("eigA"),a.get("G_lmin")))
    print(f"-- {names[0].split('_')[0]} {var}: N, kappa exact, kappa Ritz, Jacobi kappa exact, Jacobi Ritz, iters li, iters Jacobi, spec_li, eigA")
    for r in rows: print("  ",r[:7], None if r[7] is None else [round(x,4) for x in r[7]], None if r[8] is None else [round(x,3) for x in r[8]])
    def fit(x,y,lab):
        x=np.array(x,float); y=np.array(y,float)
        if len(x)<3: return
        p=np.polyfit(np.log(x),np.log(y),1); res=np.log(y)-np.polyval(p,np.log(x))
        # last three points only
        p3=np.polyfit(np.log(x[-3:]),np.log(y[-3:]),1)
        print(f"   power law {lab} ~ N^{p[0]:.3f} (all {len(x)} points, max |log residual| {abs(res).max():.3f}); last 3 points: N^{p3[0]:.3f};  expected for kappa ~ L: N^{1/dim:.3f}")
    ex=[(r[0],r[1]) for r in rows if r[1]]; 
    if ex: fit(*zip(*ex),"kappa_li exact")
    rz=[(r[0],r[2]) for r in rows if r[2]]
    if rz: fit(*zip(*rz),"kappa_li Ritz")
    jd=[(r[0],r[3]) for r in rows if r[3]]
    if jd: fit(*zip(*jd),"kappa_Jacobi exact")
    fit([r[0] for r in rows],[r[5] for r in rows],"iters li"); fit([r[0] for r in rows],[r[6] for r in rows],"iters Jacobi")
    # linear model kappa = a + b L
    if len(ex)>=3:
        N,k=map(np.array,zip(*ex)); L=N**(1/dim); p=np.polyfit(L,k,1); print(f"   linear kappa = {p[1]:.3f} + {p[0]:.4f} N^(1/{dim}); residuals {np.round(k-np.polyval(p,L),3)}")
        N,k=map(np.array,zip(*[(r[0],r[5]) for r in rows])); p=np.polyfit(np.log(N),k,1); print(f"   iters li = {p[1]:.2f} + {p[0]:.2f} ln N; residuals {np.round(k-np.polyval(p,np.log(N)),2)}")
for var in ("li8-10","li10-12","li4-6","li6-8"):
    fam([f"graphene_{n}" for n in (5,9,14,22,30)],var,2)
for var in ("li10-12","li4-6"):
    fam([f"diamond_{n}" for n in (6,9,13,17,22)],var,3)
fam([f"waterbox_{n}" for n in (4,6,8,10,12,14)],"li8-10",3)
