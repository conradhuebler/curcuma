# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 20, 2026, RWP-Q Q50; AI-generated, machine-run only): follow-up of an FD value above the gate, see q50_followup.out
import sys; sys.path.insert(0,'/home/conrad/src/curcuma_branches/merge_hybrid/test_cases/revgfnff_q50')
import q50_k3_fd as K
b,ref=sys.argv[1],sys.argv[2]
at=K.read('/home/conrad/src/curcuma_branches/revgfnff/curcuma/test_cases/revgfnff_q49/geoms/nh3.xyz')
for label,args in [('plain gfnff',['-method','gfnff']),('gfnff switches',['-method','gfnff','-gfnff.hb_basicity_scale','N:0.5;Nconj:0.15','-gfnff.hb_scale_cross','0.5','-gfnff.pair_repulsion','N-H:3000:3.5;O-H:3000:3.5','-gfnff.pair_repulsion_region','1-4']),('gfnff orbit',['-method','gfnff','-gfnff.inversion_role_rule','orbit'])]:
  for bb in (b,ref):
    e0,g,*_=K.sp(bb,at,args); out=[]
    for i in range(7):
      for c in range(3):
        e=[]
        for s in (1,-1):
          a2=[list(x) for x in at]; a2[i][1+c]+=s*1e-4; e.append(K.sp(bb,a2,args)[0])
        out.append((abs((e[0]-e[1])/2e-4-g[i][c]),i+1,c))
    out.sort(reverse=True); print(label, 'NEW' if bb==b else 'REF', ['%.1e atom%d c%d'%x for x in out[:3]])
