import json, sys
K=627.5095; r=json.load(open('m3.json'))
name=sys.argv[1]; arms=sys.argv[2].split(','); terms=sys.argv[3].split(',') if len(sys.argv)>3 else []
d=r[name]; ref=d['ref']; i0=d['imin']
print(name,'ref-min frame',i0,d['lab'][i0])
hdr='%-10s %7s'%('label','ref')
for a in arms: hdr+=' %9s'%a[:9]+''.join(' %6s'%t[:6] for t in terms)
print(hdr)
for i in range(len(ref)):
    line='%-10s %7.1f'%(d['lab'][i],(ref[i]-ref[i0])*K)
    for a in arms:
        x=d[a]
        if i not in x['idx'] or i0 not in x['idx']: line+=' %9s'%'-'+''.join(' %6s'%'-' for t in terms); continue
        j=x['idx'].index(i); j0=x['idx'].index(i0)
        line+=' %9.1f'%((x['e'][j]-x['e'][j0])*K)+''.join(' %6.1f'%((x['terms'].get(t,[0]*len(x['e']))[j]-x['terms'].get(t,[0]*len(x['e']))[j0])*K) for t in terms)
    print(line)
