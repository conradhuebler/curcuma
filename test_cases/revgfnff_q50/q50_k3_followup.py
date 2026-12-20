# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 20, 2026, RWP-Q Q50; AI-generated, machine-run only): follow-up of an FD value above the gate, see q50_followup.out
import sys; sys.path.insert(0,'/home/conrad/src/curcuma_branches/merge_hybrid/test_cases/revgfnff_q50')
import q50_k3_fd as K, q50_k6_hybrid as H
b='/home/conrad/src/curcuma_branches/merge_hybrid/release_q50/curcuma'
at=K.read('/home/conrad/src/curcuma_branches/revgfnff/curcuma/test_cases/revgfnff_q49/geoms/nh3.xyz')
K.fd_case(b,'gfnff orbit + switches NH3-H2O',at,['-method','gfnff','-gfnff.inversion_role_rule','orbit','-gfnff.hb_basicity_scale','N:0.5;Nconj:0.15','-gfnff.hb_scale_cross','0.5','-gfnff.pair_repulsion','N-H:3000:3.5;O-H:3000:3.5','-gfnff.pair_repulsion_region','1-4'])
ad=H.read('/home/conrad/src/curcuma_branches/merge_hybrid/test_cases/structures/clusters/acetic-acid-dimer.xyz')
args=['-method','gfn2-in-gfnff','-xtb.hybrid_qm_atoms','1-8']
e0,g=H.sp(b,ad,args); worst=(0,0,0)
for i in range(len(ad)):
  for c in range(3):
    e=[]
    for s in (1,-1):
      a2=[list(x) for x in ad]; a2[i][1+c]+=s*1e-4; e.append(H.sp(b,a2,args)[0])
    d=abs((e[0]-e[1])/2e-4-g[i][c])
    if d>worst[0]: worst=(d,i,c)
d,i,c=worst; print('worst h=1e-4',d,i+1,c)
def cd(h):
  e=[]
  for s in (1,-1):
    a2=[list(x) for x in ad]; a2[i][1+c]+=s*h; e.append(H.sp(b,a2,args)[0])
  return (e[0]-e[1])/(2*h)
f1,f2=cd(2e-4),cd(1e-4); rich=(4*f2-f1)/3
print('h=2e-4 %.3e h=1e-4 %.3e h=5e-5 %.3e richardson %.3e'%(abs(f1-g[i][c]),abs(f2-g[i][c]),abs(cd(5e-5)-g[i][c]),abs(rich-g[i][c])))
