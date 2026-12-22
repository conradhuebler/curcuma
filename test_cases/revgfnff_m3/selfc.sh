#!/bin/bash
# selfc.sh BIN XYZ TAG : batch f0, f0+0.02A random, f0 on CPU and GPU (reused calculator)
B=$1; X=$2; T=$3; D=$(dirname $0)/$T; mkdir -p $D; cd $D
python3 - "$X" <<'PY'
import sys,numpy as np
L=open(sys.argv[1]).read().split('\n'); n=int(L[0]); at=[l.split() for l in L[2:2+n]]
x=np.array([[float(v) for v in a[1:4]] for a in at]); rng=np.random.default_rng(3); y=x+rng.uniform(-0.02,0.02,x.shape)
def fr(p): return [str(n),'f']+['%s %.10f %.10f %.10f'%(a[0],*q) for a,q in zip(at,p)]
open('t.xyz','w').write('\n'.join(fr(x)+fr(y)+fr(x))+'\n')
PY
COM=(-method gfnff -no_bmt -threads 8 -verbosity 1 -gfnff.cache_topology false -batch true -batch_reuse_topology true -gradient true)
$B -sp t.xyz "${COM[@]}" -batch_out c.jsonl > c.log 2>&1; $B -sp t.xyz "${COM[@]}" -batch_out g.jsonl -gpu cuda -gpu_strict true > g.log 2>&1; echo "gpu rc $?"
python3 - <<'PY'
import json,numpy as np
L=lambda f:[json.loads(l) for l in open(f) if l.strip()]
a=L('c.jsonl');b=L('g.jsonl')
E=lambda x:[f['energy_eh'] for f in x]
ea,eb=E(a),E(b)
print('N=%d self(E2-E0): cpu %.2e gpu %.2e | cpu-gpu f1 %.2e f2 %.2e'%(a[0]['natoms'],ea[2]-ea[0],eb[2]-eb[0],ea[1]-eb[1],ea[2]-eb[2]))
PY
