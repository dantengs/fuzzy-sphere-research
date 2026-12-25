"""Second implementation of every nonidentity finite-group trace."""
import json
import time
from count_dimensions import trace,HERE,q00_weights

results = []
for n in (8,9,10):
    started = time.perf_counter()
    reference = json.loads((HERE/f'dimensions_N{n}.json').read_text())
    p,x1,x2,x,ry = trace.dqcp_generators(n)
    c = trace.compose(p,ry)
    weights = trace.mode_weights(n)
    for row in reference['discrete_traces']:
        mask = row['mask']
        if mask == 0:
            continue
        transform = trace.group_transform((c,x1,x2,x),mask)
        for m,key in ((4,'M2_trace'),(6,'M3_trace')):
            if transform.ph:
                actual = trace.particle_hole_trace(transform,weights,(2*n,m,0,0),'generating_function')
            else:
                actual = trace.number_trace_forward(transform,weights,(2*n,m,0,0))
            assert actual == row[key], (n,mask,m,actual,row[key])
    results.append({'N':n,'nonidentity_traces_checked':30,'status':'EXACT_AGREEMENT','seconds':time.perf_counter()-started})
    print(results[-1],flush=True)
(HERE/'discrete_verification.json').write_text(json.dumps(results,indent=2)+'\n')
