# Claude Generated: CHCl3...H-X contact scans (X = CH3, OH), side-on approach to Cl
import numpy as np, os
s3=np.sqrt(3)
d=[np.array(v)/s3 for v in [(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]]
C=np.zeros(3); Cl=[1.77*d[i] for i in range(3)]; H=1.09*d[3]
chcl3=[('C',C)]+[('Cl',c) for c in Cl]+[('H',H)]
# direction perpendicular to d1, pointing away from Cl2/Cl3
p=np.cross(d[0],np.cross(d[1]+d[2],d[0])); p=-p/np.linalg.norm(p)
ang=np.radians(180-110)  # angle C-Cl...H = 110 deg
w=np.cos(ang)*d[0]+np.sin(ang)*p; w/=np.linalg.norm(w)
def perp(v):
    a=np.cross(v,[0,0,1.0]);
    if np.linalg.norm(a)<1e-3: a=np.cross(v,[0,1.0,0])
    return a/np.linalg.norm(a)
def probe(kind,r):
    Hc=Cl[0]+r*w
    if kind=='ch4':
        X=Hc+1.09*w; u=perp(w); v=np.cross(w,u); out=[('C',X),('H',Hc)]
        for k in range(3):
            phi=2*np.pi*k/3; dirv=np.cos(np.radians(70.53))*w+np.sin(np.radians(70.53))*(np.cos(phi)*u+np.sin(phi)*v)
            out.append(('H',X+1.09*dirv))
        return out
    else:
        X=Hc+0.96*w; u=perp(w); th=np.radians(104.5)
        dirv=-np.cos(th)*(-w)*-1  # placeholder
        dirv=np.cos(np.pi-th)*w+np.sin(np.pi-th)*u
        return [('O',X),('H',Hc),('H',X+0.96*dirv)]
def wr(fn,atoms):
    with open(fn,'w') as f:
        f.write(f"{len(atoms)}\n\n"); [f.write(f"{e} {x[0]:.6f} {x[1]:.6f} {x[2]:.6f}\n") for e,x in atoms]
wr('chcl3.xyz',chcl3); wr('ch4.xyz',probe('ch4',2.0)); wr('h2o.xyz',probe('h2o',2.0))
mind=lambda A,B:min(np.linalg.norm(a[1]-b[1]) for a in A for b in B)
for kind in ['ch4','h2o']:
    for r in [1.6,1.8,1.9,2.0,2.2,2.5,2.8,3.2]:
        pr=probe(kind,r); wr(f'{kind}_{r:.1f}.xyz',chcl3+pr)
        print(kind,r,'min dist other', round(min(np.linalg.norm(a[1]-b[1]) for a in chcl3 if a[0]!='Cl' or not np.allclose(a[1],Cl[0]) for b in pr),2))
