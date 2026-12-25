import json, sys
from pathlib import Path
REPO = Path("/home/conrad/src/curcuma_branches/revgfnff/curcuma")
sys.path.insert(0, str(REPO / "scripts"))
import mor41_validation as M
import numpy as np
AU = 627.5094740631
r = json.load(open("mor.json"))
q37 = json.load(open(REPO / "test_cases/revgfnff_q37/energies_B.json"))
rx = M.parse_reactions()
def err(E):
    return np.array([sum(c * E[n] for n, c in x["terms"].items()) * AU - x["ref"] for x in rx])
eB, eT = err(r["B"]), err(r["T"])
eQ = err({k.split("/")[1]: v["e"] for k, v in q37.items() if k.startswith("MOR41/")})
print("n", len(rx))
print("B  (b2, q51 binary) MAD %.2f MD %+.2f median %+.2f" % (np.abs(eB).mean(), eB.mean(), np.median(eB)))
print("Q37 B (md5 477e)    MAD %.2f MD %+.2f median %+.2f  max|B-Q37| %.3g" % (np.abs(eQ).mean(), eQ.mean(), np.median(eQ), np.abs(eB - eQ).max()))
print("T  (b2 + tm_x 46.5) MAD %.2f MD %+.2f median %+.2f" % (np.abs(eT).mean(), eT.mean(), np.median(eT)))
print("err>0: B %d T %d ; changed >0.01: %d ; |e| worse by >1: %d better by >1: %d; sign flips %d" % ((eB > 0).sum(), (eT > 0).sum(),
      (np.abs(eT - eB) > 0.01).sum(), (np.abs(eT) - np.abs(eB) > 1).sum(), (np.abs(eB) - np.abs(eT) > 1).sum(), ((eB > 0) & (eT < 0)).sum()))
print("B after median subtraction MAD %.2f ; T after median subtraction %.2f" % (np.abs(eB - np.median(eB)).mean(), np.abs(eT - np.median(eT)).mean()))
rng = np.random.default_rng(1); ii = rng.integers(0, 41, size=(20000, 41))
d = (np.abs(eT)[ii].mean(1) - np.abs(eB)[ii].mean(1)); print("T - B MAD %.2f CI [%.2f, %.2f]" % (np.abs(eT).mean() - np.abs(eB).mean(), *np.percentile(d, [2.5, 97.5])))
# shift per reaction = D_X * dN_X ; recover dN_X
dn = (eT - eB) / 46.5
print("dN_X implied (rounded .01):", sorted(np.round(dn, 2)))
# one-parameter refit on b2 basis and LOO
def best(e0, dn, idx):
    grid = np.linspace(0, 90, 361); return grid[np.argmin([np.abs(e0[idx] + g * dn[idx]).mean() for g in grid])]
g = best(eB, dn, np.arange(41)); print("refit D_X on b2 basis: %.2f -> MAD %.2f" % (g, np.abs(eB + g * dn).mean()))
loo = [abs(eB[i] + best(eB, dn, np.delete(np.arange(41), i)) * dn[i]) for i in range(41)]; print("LOO MAD %.2f" % np.mean(loo))
# residual after T by dN_X class
for lo, hi, lab in [(-9, -1.5, "dNX<=-2"), (-1.5, -0.5, "-1"), (-0.5, 0.5, "0"), (0.5, 1.5, "+1"), (1.5, 9, ">=2")]:
    m = (dn * -1 > lo) & (dn * -1 <= hi)
    if m.sum(): print("dN_X(prod-react) %s n=%d  meanB %+.1f medianB %+.1f meanT %+.1f medianT %+.1f MAD_T %.1f" % (lab, m.sum(), eB[m].mean(), np.median(eB[m]), eT[m].mean(), np.median(eT[m]), np.abs(eT[m]).mean()))
q40 = {x["id"]: x for x in json.load(open(REPO / "test_cases/revgfnff_q40/q40_rows.json"))}
import collections
per = collections.defaultdict(list)
for i, x in enumerate(rx):
    row = q40[i + 1]; per[row["period"]].append(i)
for p, idx in per.items():
    idx = np.array(idx); print(p, "n", len(idx), "MAD B %.1f T %.1f  MD B %+.1f T %+.1f" % (np.abs(eB[idx]).mean(), np.abs(eT[idx]).mean(), eB[idx].mean(), eT[idx].mean()))
def rk(a):
    a=np.asarray(a,float); r_=np.empty(len(a))
    for v in np.unique(a): r_[a==v]=np.mean(np.where(np.sort(a)==v)[0])
    return r_
sp=lambda a,b: np.corrcoef(rk(a),rk(b))[0,1]
dcn=[q40[i+1]["dCN1.3"] for i in range(41)]
print("Spearman eB~dN_X %.2f  eB~dCN %.2f  eT~dCN %.2f" % (sp(eB,-dn), sp(eB,dcn), sp(eT,dcn)))
for i,x in enumerate(rx):
    print(i+1, q40[i+1]["metal"], "dNX %+.0f dCN %+d ref %7.1f eB %+7.1f eT %+7.1f " % (-dn[i], dcn[i], x["ref"], eB[i], eT[i]), " ".join(f"{c:+.0f}{n}" for n,c in x["terms"].items()))
