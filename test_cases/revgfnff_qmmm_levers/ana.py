import json
r=json.load(open('res.json')); K=627.509474
keys=['Repulsion (nonbond)','Repulsion (bonded)','Dispersion','Coulomb','H-bonds','X-bonds','HB cooperativity','OverCoord','Bond']
for kind,mon in [('ch4','ch4'),('h2o','h2o')]:
  print(f'\n{kind}: dE_int kcal/mol  gfnff | revgfnff | gfn2 || gfnff components (rep_nb, rep_b, disp, coul, HB, XB) || rev - gfnff per component')
  for x in ['1.6','1.8','1.9','2.0','2.2','2.5','2.8','3.2']:
    row=[]
    for m in ['gfnff','revgfnff','gfn2']:
      row.append((r[f'{m}/{kind}_{x}']['E']-r[f'{m}/chcl3']['E']-r[f'{m}/{mon}']['E'])*K)
    def comp(m,k): return (r[f'{m}/{kind}_{x}'].get(k,0)-r[f'{m}/chcl3'].get(k,0)-r[f'{m}/{mon}'].get(k,0))*K
    g=[comp('gfnff',k) for k in keys[:6]]
    dd={k:round(comp('revgfnff',k)-comp('gfnff',k),2) for k in keys if abs(comp('revgfnff',k)-comp('gfnff',k))>0.005}
    print(x,' '.join(f'{v:+7.2f}' for v in row),'||',' '.join(f'{v:+6.2f}' for v in g),'||',dd)
