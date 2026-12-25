"""Separate numerical check of pooled four-channel results by explicit group deletion."""
from pathlib import Path
import json
import numpy as np

root = Path(__file__).resolve().parent
with (root.parent/'ensembles.jsonl').open(encoding='utf-8-sig') as f:
    data = {(r['ch'], r['arm']): np.array(r['bins']) for r in map(json.loads, f)
            if r['family']=='stage' and r['N']==12}
with (root/'diagnostics.jsonl').open(encoding='utf-8') as f:
    results = {r['ch']:r for r in map(json.loads, f)
               if r['arm']=='main+init_zeros' and r['split']=='halves'}


def test(ch, method):
    u, v = np.split(data[ch, 'main'], 2)
    a, b = np.split(data[ch, 'init_zeros'], 2)
    groups = [u, a, v, b]

    def slope(train, valid):
        m = np.arange(7, 19)
        if method == 'gevp':
            C = train[np.array([[1, 6], [6, 11]])]
            D = train[np.array([[6, 11], [11, 16]])]
            l, q = np.linalg.eig(np.linalg.solve(C, D))
            x, y = q[:, np.argmax(l)]
        elif method == 'filter':
            x, y = -train[6]/(2*train[1]), 1.
        else:
            x, y = 0., 1.
        vals = x*x*valid[m-5] + 2*x*y*valid[m] + y*y*valid[m+5]
        return -np.polyfit(m*.04, np.log(vals), 1)[0]

    def compute(k=-1, i=-1):
        parts = [len(g)*np.delete(g,i,axis=0).mean(0) if j==k else g.sum(0)
                 for j,g in enumerate(groups)]
        A, B = parts[0]+parts[1], parts[2]+parts[3]
        return .5*(slope(A,B)+slope(B,A))

    center = compute()
    se = sum((len(g)-1)*np.var([compute(k, i) for i in range(len(g))])
             for k, g in enumerate(groups))**.5
    ref = results[ch][method]['E']
    np.testing.assert_allclose([center, se], [ref['value'], ref['se']], atol=1e-8, rtol=0)


for name in ['phi_perp', 'dJ', 'tensor_T', 'dT']:
    for key in ['gevp', 'filter', 'delayed']:
        test(name, key)
print('12 pooled results checked using explicit deletion, nonsymmetric eig and polyfit.')
