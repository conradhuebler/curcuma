import json,sys
import numpy as np
from collections import defaultdict
REPO="/home/conrad/src/curcuma_branches/revgfnff/curcuma"
sys.path.insert(0,REPO+"/scripts")
import gmtkn55_reactions as G
rx,pr=G.load_reactions(strict=False)
def load(p): return {k[8:]:v["e"] for k,v in json.load(open(p)).items() if k.startswith("GMTKN55/")}
E={"A":load(REPO+"/test_cases/revgfnff_q37/energies_A.json"),"B":load(REPO+"/test_cases/revgfnff_q37/energies_B.json"),"X":load(sys.argv[1])}
print("structures changed X vs B (>1e-7 Eh): %d of %d"%(sum(1 for k in E["B"] if abs(E["B"][k]-E["X"][k])>1e-7),len(E["B"])))
by=defaultdict(list)
for r in rx: by[r.subset].append(r)
subs=sorted(by); refabs={s:np.mean([abs(r.ref) for r in by[s]]) for s in subs}; mean_abs=np.mean(list(refabs.values()))
nref={s:len(by[s]) for s in subs}; N=sum(nref.values()); fac={s:nref[s]*mean_abs/refabs[s] for s in subs}
err={a:{s:np.array([G.evaluate(r,E[a])-r.ref for r in by[s]]) for s in subs} for a in E}
mad=lambda e:np.abs(e).mean()
wt={a:sum(fac[s]*mad(err[a][s]) for s in subs)/N for a in E}
print("WTMAD-2 A %.2f B %.2f X %.2f (n=%d)"%(wt["A"],wt["B"],wt["X"],N))
rng=np.random.default_rng(1); NB=20000; d=np.zeros(NB)
for s in subs:
    ii=rng.integers(0,nref[s],size=(NB,nref[s])); d+=fac[s]*(np.abs(err["X"][s])[ii].mean(1)-np.abs(err["B"][s])[ii].mean(1))
d/=N; print("X - B WTMAD-2 %+.2f [%.2f, %.2f]"%(wt["X"]-wt["B"],*np.percentile(d,[2.5,97.5])))
rows=[(mad(err["X"][s])-mad(err["B"][s]),s) for s in subs]
print("sets moved > 0.05 (MAD B -> X, gfnff A, n):")
for dm,s in sorted(rows):
    if abs(dm)>0.05: print("  %-10s n=%3d  %8.2f -> %8.2f (%+.2f)  A %8.2f  dWT2 %+.3f  %s"%(s,nref[s],mad(err["B"][s]),mad(err["X"][s]),dm,mad(err["A"][s]),fac[s]*dm/N,"ruleA-viol" if mad(err["X"][s])>mad(err["A"][s])+0.05 and nref[s]>=10 else ""))
