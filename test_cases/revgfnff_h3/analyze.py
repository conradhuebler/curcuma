"""H3 analysis (Claude generated): validity checks, errors, bootstrap. Usage: python3 analyze.py"""
import json, numpy as np, itertools
AU=627.5094740631
CR={'H':.31,'C':.76,'N':.71,'O':.66,'P':1.07,'Cl':1.02,'Ni':1.24,'Fe':1.32,'Co':1.26,'Ru':1.46,'Os':1.44,'Rh':1.42,'Ir':1.41,'Pd':1.39,'Pt':1.36}
META=json.load(open('reactions.json')); SP={s['name']:s for s in json.load(open('species.json'))}
def rd(f):
    L=open(f).read().split('\n')[2:]; return [(l.split()[0],np.array(l.split()[1:4],float)) for l in L if l.strip()]
def contacts(a,fac=1.25):
    c=set()
    for i,j in itertools.combinations(range(len(a)),2):
        d=np.linalg.norm(a[i][1]-a[j][1]); t=fac*(CR[a[i][0]]+CR[a[j][0]])
        if a[i][0]=='H' and a[j][0]=='H': t=1.0
        if d<t: c.add((i,j))
    return c
def checks(rid,m):
    notes=[]
    for kind in ('complex','product'):
        s=SP[f'{rid}_{kind}']
        if s.get('err') or s.get('gnorm') is None or s['gnorm']>=1e-3: notes.append(f'{kind}: opt not converged/failed (gnorm {s.get("gnorm")})')
        for arm in ('gfn2','B','T'):
            if s.get(arm) is None: notes.append(f'{kind}: {arm} SP missing')
    if notes: return notes
    for kind in ('complex','product'):
        c0=contacts(rd(f'g/{rid}_{kind}.xyz')); a1=rd(f'g/opt_{rid}_{kind}.xyz'); c1=contacts(a1)
        # metal-ligand contacts of the start must persist (metal is atom 0); for the product also A-B must stay unbonded
        ml0={p for p in c0 if 0 in p}; ml1={p for p in c1 if 0 in p}
        # constructed M-L contact set uses the metal's direct neighbours only; compare against bonded donor atoms
        if ml0-ml1: notes.append(f'{kind}: lost M contacts {sorted(ml0-ml1)}')
        if kind=='product':
            n=len(a1); 
            # A and B are the last atoms of the product list: find them by element order from start file
            a0=rd(f'g/{rid}_product.xyz')
            # donors for A/B: first atoms whose position index corresponds to ligand A/B (last two ligands) -> use distance A-B of the ligand donor atoms
            pass
    return notes
rows=[]; bad=[]
def ab_pair(rid,m):
    """indices of donor atoms A, B in product file: ligand A/B are built last"""
    ls=m['ligands']; 
    size={'Cl':1,'H':1,'CO':2,'CH3':4,'PH3':4,'NH3':4}
    k=1+sum(size[l] for l in ls)
    iA=k; iB=k+size[m['A']]
    return iA,iB
for rid,m in META.items():
    notes=checks(rid,m)
    if not notes:
        a=rd(f'g/opt_{rid}_product.xyz'); iA,iB=ab_pair(rid,m)
        el={'H':'H','Cl':'Cl','CH3':'C'}
        assert a[iA][0]==el[m['A']] and a[iB][0]==el[m['B']], (rid,a[iA][0],a[iB][0])
        dAB=np.linalg.norm(a[iA][1]-a[iB][1]); tAB=1.0 if (a[iA][0]=='H' and a[iB][0]=='H') else 1.25*(CR[a[iA][0]]+CR[a[iB][0]])
        dMA=np.linalg.norm(a[iA][1]-a[0][1]); dMB=np.linalg.norm(a[iB][1]-a[0][1])
        if dAB<tAB: notes.append(f'product: A-B bonded ({dAB:.2f} A)')
    sub=m['A']+m['B']; sub={'HH':'H2','CH3Cl':'CH3Cl','ClCl':'Cl2','HCl':'HCl'}[sub]
    S=SP[f'sub_{sub}']
    if S.get('gnorm') is None or S['gnorm']>=1e-3: notes.append('substrate opt not converged')
    e={}
    for arm in ('gfn2','B','T'):
        try: e[arm]=(SP[f'{rid}_product'][arm]-SP[f'{rid}_complex'][arm]-S[arm])*AU
        except Exception: e[arm]=None
    rows.append(dict(id=rid,metal=m['metal'],group=m['group'],sub=sub,ref=e['gfn2'],B=e['B'],T=e['T'],notes=notes,
        dAB=float(dAB) if 'dAB' in dir() else None))
json.dump(rows,open('reactions_result.json','w'),indent=1)
def stats(rs,tag):
    if not rs: print(tag,'n=0'); return
    eB=np.array([r['B']-r['ref'] for r in rs]); eT=np.array([r['T']-r['ref'] for r in rs]); n=len(rs)
    d=np.abs(eT)-np.abs(eB); rng=np.random.default_rng(1); bs=[d[rng.integers(0,n,n)].mean() for _ in range(10000)]
    lo,hi=np.percentile(bs,[2.5,97.5])
    print(f'{tag:12s} n={n:2d} MAD B {np.abs(eB).mean():7.2f} T {np.abs(eT).mean():7.2f} gain {1-np.abs(eT).mean()/np.abs(eB).mean():6.2f} | mean err B {eB.mean():7.2f} T {eT.mean():7.2f} | med|err| B {np.median(abs(eB)):.1f} T {np.median(abs(eT)):.1f} max|err| B {abs(eB).max():.1f} T {abs(eT).max():.1f} | dMAD {d.mean():7.2f} [{lo:.2f},{hi:.2f}]'+('  (n<6 uninformative)' if n<6 else ''))
print('id metal sub  GFN2   B   T   errB errT  notes')
for r in rows:
    if r['ref'] is None: print(r['id'],'no energies',r['notes']); continue
    print(f"{r['id']:4s} {r['metal']:2s} {r['sub']:5s} {r['ref']:8.1f} {r['B']:8.1f} {r['T']:8.1f} {r['B']-r['ref']:8.1f} {r['T']-r['ref']:8.1f} {'; '.join(r['notes'])}")
ok=[r for r in rows if not r['notes'] and int(r['id'][1:])<=15]
for g in (None,'3d','4d5d'):
    stats([r for r in ok if g is None or r['group']==g],'primary '+(g or 'all'))
allc=[r for r in rows if r['ref'] is not None]
for g in (None,'3d','4d5d'):
    stats([r for r in allc if g is None or r['group']==g],'allSP '+(g or 'all'))
