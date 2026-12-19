import json, sys
K=627.5095; r=json.load(open('m1b.json'))
arms=[a for a in r['ch4'] if a not in('orca','coord','old_rev_react','old_gfnff_reperc')]
def rel(v): return [(x-v[0])*K for x in v]
print('Endpunkt E(letzter Frame)-E(Frame 0), kcal/mol; ORCA r2SCAN-3c; n=1 Pfad je Fall')
print('%-18s'%'arm'+''.join('%8s'%s for s in r)+'  |Endp|7  MAE188  MAE(7 o.B)')
print('%-18s'%'ORCA'+''.join('%8.1f'%rel(r[s]['orca'])[-1] for s in r))
def row(name, get):
    ends=[];errs=[];errs7=[]
    line='%-18s'%name
    for s in r:
        o=rel(r[s]['orca']); e=rel(get(s)); line+='%8.1f'%e[-1]
        if s!='B': ends.append(abs(e[-1]-o[-1])); errs7+= [abs(a-b) for a,b in zip(e,o)]
        errs+=[abs(a-b) for a,b in zip(e,o)]
    print(line+'  %7.1f %7.1f %7.1f'%(sum(ends)/len(ends), sum(errs)/len(errs), sum(errs7)/len(errs7)))
row('old_rev_react(Okt)', lambda s:r[s]['old_rev_react'])
row('old_gfnff_reperc', lambda s:r[s]['old_gfnff_reperc'])
for a in arms: row(a, lambda s:r[s][a]['e'])
if len(sys.argv)>1:
    s,a=sys.argv[1],sys.argv[2]; t=r[s][a]['terms']; o=rel(r[s]['orca']); e=rel(r[s][a]['e'])
    keys=[k for k in t if isinstance(t[k][0],(int,float)) and max(abs(x) for x in rel(t[k]))>1.0]
    print(s,a,'coord orca tot err',' '.join(k[:10] for k in keys))
    for i in range(len(o)): print('%6.3f %6.1f %6.1f %6.1f '%(r[s]['coord'][i],o[i],e[i],e[i]-o[i])+' '.join('%9.1f'%rel(t[k])[i] for k in keys))
