"""H3: construct start geometries (Claude generated). Output: g/<species>.xyz. Usage: python3 build.py"""
import numpy as np, os, json
L3D = {'Ni','Fe','Co'}
# (donor-metal bond length 3d, 4d/5d)
BL = {'Cl':(2.25,2.35),'H':(1.50,1.60),'CH3':(2.00,2.10),'CO':(1.80,1.90),'PH3':(2.20,2.30),'NH3':(2.00,2.10)}
def rot_z_to(d):
    d=np.array(d,float); d/=np.linalg.norm(d); z=np.array([0,0,1.])
    v=np.cross(z,d); c=z@d
    if np.linalg.norm(v)<1e-9: return np.eye(3) if c>0 else np.diag([1,-1,-1.])
    K=np.array([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]])
    return np.eye(3)+K+K@K/(1+c)
def frag(name):
    """atoms in local frame, donor at origin, metal along -z"""
    def tri(el,r,th):
        out=[]
        for k in range(3):
            ph=2*np.pi*k/3; t=np.radians(th)
            out.append(('H',[r*np.sin(t)*np.cos(ph),r*np.sin(t)*np.sin(ph),r*np.cos(t)]))
        return out
    if name=='Cl': return [('Cl',[0,0,0])]
    if name=='H': return [('H',[0,0,0])]
    if name=='CO': return [('C',[0,0,0]),('O',[0,0,1.15])]
    if name=='CH3': return [('C',[0,0,0])]+tri('H',1.09,70.5)
    if name=='PH3': return [('P',[0,0,0])]+tri('H',1.42,63.0)
    if name=='NH3': return [('N',[0,0,0])]+tri('H',1.01,70.5)
def build(metal,ligs):
    """ligs: list of (name, direction)"""
    atoms=[(metal,np.zeros(3))]
    idx=0 if metal not in L3D else 0
    for name,d in ligs:
        d=np.array(d,float); d/=np.linalg.norm(d)
        bl=BL[name][0 if metal in L3D else 1]
        R=rot_z_to(d)
        for el,p in frag(name):
            atoms.append((el,d*bl+R@np.array(p)))
    return atoms
def write(path,atoms,comment=''):
    with open(path,'w') as f:
        f.write(f"{len(atoms)}\n{comment}\n")
        for el,p in atoms: f.write(f"{el:2s} {p[0]:12.6f} {p[1]:12.6f} {p[2]:12.6f}\n")
X=np.array([1,0,0.]);Y=np.array([0,1,0.]);Z=np.array([0,0,1.])
RX = {  # id: metal, ligands, A, B, geometry class of reactant
 'R1':('Rh',['NH3','NH3','Cl','CO'],'H','H','sp'),
 'R2':('Ir',['NH3','NH3','Cl','CO'],'CH3','Cl','sp'),
 'R3':('Ir',['NH3','NH3','Cl','CO'],'Cl','Cl','sp'),
 'R4':('Pd',['PH3','PH3'],'CH3','Cl','l2'),
 'R5':('Pt',['PH3','PH3'],'H','H','l2'),
 'R6':('Pt',['PH3','PH3'],'Cl','Cl','l2'),
 'R7':('Os',['CO']*4,'H','H','ss'),
 'R8':('Ru',['CO']*4,'CH3','Cl','ss'),
 'R9':('Pd',['NH3','NH3'],'Cl','Cl','l2'),
 'R10':('Ni',['PH3','PH3'],'H','H','l2'),
 'R11':('Ni',['PH3','PH3'],'CH3','Cl','l2'),
 'R12':('Fe',['CO','CO','PH3','PH3'],'H','H','ss'),
 'R13':('Co',['PH3','PH3','Cl','CO'],'H','H','ss'),
 'R14':('Fe',['CO','CO','PH3','PH3'],'CH3','Cl','ss'),
 'R15':('Ni',['NH3','NH3'],'H','Cl','l2'),
 'R16':('Pd',['PH3','PH3'],'H','H','l2'),
 'R17':('Ni',['PH3','PH3'],'Cl','Cl','l2'),
 'R18':('Ru',['CO']*4,'H','Cl','ss'),
 'R19':('Fe',['CO','CO','PH3','PH3'],'H','Cl','ss'),
}
os.makedirs('g',exist_ok=True)
meta={}
for rid,(m,ls,A,B,cls) in RX.items():
    if cls=='l2':
        comp=build(m,[(ls[0],Z),(ls[1],-Z)])
        prod=build(m,[(ls[0],X),(ls[1],Y),(A,-X),(B,-Y)])
    else:
        # octahedral product: A +z, B +y, L1 +x, L2 -x, L3 -y, L4 -z
        pos=[X,-X,-Y,-Z]
        prod=build(m,[(ls[i],pos[i]) for i in range(4)]+[(A,Z),(B,Y)])
        if cls=='sp': comp=build(m,[(ls[0],X),(ls[1],-X),(ls[2],Y),(ls[3],-Y)])
        else: comp=build(m,[(ls[i],pos[i]) for i in range(4)])
    write(f'g/{rid}_complex.xyz',comp,rid+' complex start'); write(f'g/{rid}_product.xyz',prod,rid+' product start')
    meta[rid]=dict(metal=m,ligands=ls,A=A,B=B,start=cls,group='3d' if m in L3D else '4d5d')
json.dump(meta,open('reactions.json','w'),indent=1)
for n,x in {'H2':[('H',[0,0,0]),('H',[0,0,0.75])],'CH3Cl':[('C',[0,0,0]),('Cl',[0,0,1.78]),('H',[1.03,0,-0.36]),('H',[-0.51,0.89,-0.36]),('H',[-0.51,-0.89,-0.36])],
  'Cl2':[('Cl',[0,0,0]),('Cl',[0,0,2.0])],'HCl':[('H',[0,0,0]),('Cl',[0,0,1.28])]}.items():
    write(f'g/sub_{n}.xyz',[(e,np.array(p,float)) for e,p in x],n+' substrate')
print('ok',len(meta))
