from common import *
# cumulative row sums Q(R) of the local block inverse column of a central atom; eps(R,Rext)
def center_atoms(X, el, n=6, elem="C"):
    c = X.mean(0); d = np.linalg.norm(X - c, axis=1); order = np.argsort(d)
    return [i for i in order if el is None or el[i] == elem][:n]
def qcurve(X, A, i, Rext, Rs):
    tree = cKDTree(X); idx = np.array(sorted(tree.query_ball_point(X[i], Rext))); r = np.linalg.norm(X[idx] - X[i], axis=1)
    k = int(np.searchsorted(idx, i)); e = np.zeros(len(idx)); e[k] = 1
    x = sla.cho_solve(sla.cho_factor(A[np.ix_(idx, idx)], lower=True), e)
    return [x[r <= R].sum() for R in Rs], x.sum(), len(idx), (r, x)
for tag, nm, xyz, elem in [("m1","diamond_22__li10-12","scen/diamond_22.xyz","C"),("m1","graphene_30__li10-12","scen/graphene_30.xyz","C"),("m1","waterbox_10__li10-12","scen/waterbox_10.xyz",None),("m2","chain1410__li10-12",None,None)]:
    meta, A, X, frag, b, G = load(f"{RUNS}/{tag}/{nm}/dump")
    el = None
    if xyz:
        el, X0 = read_elems(f"{RUNS}/{xyz}"); print(nm, "geometry matches xyz:", np.abs(X0 - X).max())
    cen = center_atoms(X, el if elem else None, n=6, elem=elem)
    print("==", nm, "N", len(X), "central atoms", cen, "elements", None if el is None else el[cen])
    print("  diag A", A[cen[0],cen[0]])
    # shell structure of central atom
    Rs = np.arange(2.0, 16.01, 0.5)
    for Rext_mode in ("R+2", "20"):
        out = []
        for R in Rs:
            Rext = R + 2 if Rext_mode == "R+2" else 20.0
            vals = []; tt = []
            for i in cen:
                q, t, n, _ = qcurve(X, A, i, Rext, [R]); vals.append(q[0]); tt.append(t)
            out.append((R, np.mean(vals), np.mean(tt), n))
        print("  Rext =", Rext_mode, ": R, mean truncated row sum eps(R), mean full-block sum t, block size")
        for o in out: print(f"    {o[0]:5.1f} {o[1]:+.5f} {o[2]:+.5f} {o[3]}")
    # entries by shell for first central atom with Rext=20
    _, _, _, (r, x) = qcurve(X, A, cen[0], 20.0, [1])
    o = np.argsort(r); r = r[o]; x = x[o]
    sh = np.round(r, 1); print("  shells (r, count, sum of entries, cumulative):")
    cum = 0
    for s in np.unique(sh)[:30]:
        m = sh == s; cum += x[m].sum(); print(f"    {s:5.1f} {m.sum():3d} {x[m].sum():+.5f} {cum:+.5f}")
