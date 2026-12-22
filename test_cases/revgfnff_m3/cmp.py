import json,sys,numpy as np
def load(d):
    L=[json.loads(l) for l in open(d+'/m.diag.jsonl')]
    E=[sum(x['energy'].values()) for x in L]; Q=[np.array(x['charges']) for x in L]; G=[np.array(x['gradient_norm']) for x in L]
    return np.array(E),Q,G
a=load(sys.argv[1]); b=load(sys.argv[2])
dE=np.abs(a[0]-b[0]); dq=[abs(x-y).max() for x,y in zip(a[1],b[1])]; dg=[abs(x-y).max() for x,y in zip(a[2],b[2])]
print('%-12s %-12s rec0 dE %.2e dq %.2e dgn %.2e | rec9 dE %.2e dq %.2e | maxdE %.2e'%(sys.argv[1].split('/')[-1],sys.argv[2].split('/')[-1],dE[0],dq[0],dg[0],dE[-1],dq[-1],dE.max()))
