# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 20, 2026, RWP-Q Q50; AI-generated, machine-run only): follow-up of an FD value above the gate, see q50_followup.out
import sys; sys.path.insert(0,'/home/conrad/src/curcuma_branches/merge_hybrid/test_cases/revgfnff_q50')
import q50_k6_hybrid as H
b='/home/conrad/src/curcuma_branches/revgfnff/curcuma/release_m/curcuma'
ad=H.read('/home/conrad/src/curcuma_branches/merge_hybrid/test_cases/structures/clusters/acetic-acid-dimer.xyz')
for lab,at,args in [('gfnff all',ad,['-method','gfnff']),('gfnff region',ad[:8],['-method','gfnff']),('gfn2 region',ad[:8],['-method','gfn2']),('gfn2 all',ad,['-method','gfn2'])]:
  e0,g=H.sp(b,at,args); i,c=0,1; e=[]
  for s in (1,-1):
    a2=[list(x) for x in at]; a2[i][1+c]+=s*1e-4; e.append(H.sp(b,a2,args)[0])
  print(lab,'atom1 y: |g-FD| %.3e'%abs((e[0]-e[1])/2e-4-g[i][c]))
