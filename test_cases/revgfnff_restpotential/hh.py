import subprocess,re,os,tempfile,math
B="/home/conrad/src/curcuma_branches/revgfnff/curcuma/test_cases/revgfnff_q51/curcuma_release_m"; K=627.5094740631
def E(atoms,meth):
    d=tempfile.mkdtemp(prefix="h_",dir="w")
    open(d+"/t.xyz","w").write("%d\n\n"%len(atoms)+"".join("%s %.8f %.8f %.8f\n"%tuple(a) for a in atoms))
    o=subprocess.run([B,"-sp","t.xyz","-method",meth,"-verbosity","1","-no_bmt","-threads","1","-gfnff.cache_topology","false"],capture_output=True,text=True,cwd=d).stdout
    o=re.sub(r'\x1b\[[0-9;]*m','',o); m=re.search(r'Single Point Energy = (\S+)',o); return float(m.group(1))
t=math.radians(109.4712); 
ch4=[["C",0,0,0],["H",0,0,1.09]]+[["H",1.09*math.sin(t)*math.cos(p),1.09*math.sin(t)*math.sin(p),1.09*math.cos(t)] for p in (0,2*math.pi/3,4*math.pi/3)]
def water_along(axis_pt, direction, r):
    # H_w at axis_pt + r*direction, O further 0.96, H2 at 104.5 deg
    ux,uy,uz=direction; hx=[axis_pt[i]+r*direction[i] for i in range(3)]; o=[hx[i]+0.96*direction[i] for i in range(3)]
    a=math.radians(180-104.5)
    # perpendicular vector
    px,py,pz=(0,0,1) if abs(uz)<0.9 else (1,0,0)
    h2=[o[i]+0.96*(math.cos(a)*direction[i]+math.sin(a)*(px,py,pz)[i]) for i in range(3)]
    return [["H",*hx],["O",*o],["H",*h2]]
bz=[]
for k in range(6):
    p=math.radians(60*k); bz.append(["C",1.39*math.cos(p),1.39*math.sin(p),0]); bz.append(["H",2.48*math.cos(p),2.48*math.sin(p),0])
systems={"CH4_HH":(ch4,(0,0,1.09),(0,0,1)),"C6H6_HH":(bz,(2.48,0,0),(1,0,0)),"C6H6_HC_perp":(bz,(1.39,0,0),(0,0,1))}
meths=("gfn2","gfnff","revgfnff")
for name,(A,pt,dr) in systems.items():
    eA={m:E(A,m) for m in meths}; w0=water_along(pt,dr,5.0); eW={m:E(w0,m) for m in meths}
    print("==",name,"  r(A)   gfn2   gfnff   b2   b2-gfn2")
    for r in (1.6,1.8,1.9,2.0,2.1,2.2,2.4,2.6,3.0):
        w=water_along(pt,dr,r); v=[(E(A+w,m)-eA[m]-eW[m])*K for m in meths]
        print("   %.1f  %+7.2f %+7.2f %+7.2f  %+7.2f"%(r,*v,v[2]-v[0]))
