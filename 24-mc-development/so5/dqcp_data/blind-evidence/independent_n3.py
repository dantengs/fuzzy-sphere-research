"""Independent post-freeze N=3 ground-state spectral check, no PQMC result input."""
from pathlib import Path
import json
import numpy as np
from validation.fock import contact, trial
from validation.path import probes

n = 3
H, singlets, _, groups = probes(n, 1)
sectors = {}
residuals = []
for s in range(3):
    h = H if s == 0 else contact(n, (n+s,n-s), 1)[0]
    w, v = np.linalg.eigh(h.toarray())
    err = float(np.max(np.abs(h@v-v*w)))
    assert err < 1e-11
    residuals.append(err)
    sectors[s] = w,v
w,v = sectors[0]
e0 = w[0]
basis = v[:,abs(w-e0)<1e-10]
ground = basis@(basis.T@trial(n))
assert np.linalg.norm(ground)>1e-8 and basis.shape[1]==1
ground /= np.linalg.norm(ground)
q,phi,tensor = (x[1] for x in groups)
ops = dict(phi_perp=(1,q[:1]),dphi=(1,q[1:4]),ddphi=(1,q[4:9]),current_J=(1,q[9:12]),
           dJ=(1,q[12:]),phi_para=(0,phi),tensor_T=(2,tensor[:1]),dT=(2,tensor[1:]),
           singlet_0=(0,singlets[:1]),singlet_2=(0,singlets[1:]))
rows = {}
for name,(s,operators) in ops.items():
    w,v = sectors[s]
    strength = np.mean([abs(v.T @ (op@ground))**2 for op in operators],axis=0)
    assert len(operators) in (1,3,5) and w[0]>=e0-1e-10
    hits = np.flatnonzero((w-e0>1e-10)&(strength>1e-12))
    if not hits.size:
        print(name,'unresolved')
        continue
    i = hits[0]
    same = abs(w-w[i])<1e-10
    rows[name] = dict(level=f"sector-{s}-cluster-{i}",ell=len(operators)//2,delta_sz=s,
                      weight=float(strength[same].sum()),gap=float(w[i]-e0))
    print(name,rows[name])
print(len(rows),e0,residuals)
data = dict(schema="dqcp-ed-gaps/1",source="2b8f457 validation.fock and validation.path.probes, independent_n3.py, unique ground in Sz=0, threshold 1e-12, level tolerance 1e-10",
            model=dict(n=3,g=1,unit="V0",model="SO5-contact-v2",convention="LLL-spin-v2",relatives=[0,2]),channels=rows)
with Path(__file__).with_name("n3-ed.json").open("x",encoding="utf8") as f:
    json.dump(data,f,indent=2,allow_nan=False)
