"""Collect MC-only diagnostics after all array tasks for one size finish."""
import csv
from itertools import combinations
import json
from pathlib import Path
import sys
import numpy as np
from convergence import TASKS, BETAS, DTS, REPS, GROUPS, indices, inputs, LABELS, AXES, BLOCKS, PAIRS


def issues(x, j):
    flags = []
    v,se,bias = x['value'],x['se'],x['bias']
    if not x['support'][j] or not x['condition'] <= 1e9:
        flags.append('metric')
    if not x['relative_g_se'][j] <= .05 or not v[8+j]-4*se[8+j] >= .1:
        flags.append('denominator/phase')
    for key,ok in [('ess',lambda a:a>=.05*x['count']),('largest',lambda a:a<=.01),
                   ('cancellation',lambda a:a<=1e6)]:
        if not ok(x[key][:,j,j]).all():
            flags.append(key)
    for k in (j,4+j):
        if k == 4:
            continue
        if not np.isfinite(v[k]) or not 0 < se[k] <= (.05 if x['count']==BLOCKS*PAIRS//2 else .035):
            flags.append(AXES[k]+' precision')
        if not abs(bias[k]) <= .5*se[k] or not x['max_delete_shift'][k] <= .5*se[k]:
            flags.append(AXES[k]+' influence')
    return flags


def comparisons():
    # Only independent operands here. Never use overlapping half/full quadrature.
    for p in range(9):
        for b in range(len(BETAS)):
            for d in range(2):
                for r in range(REPS):
                    a = (p,b,d,r)
                    yield 'count',a,'first',a,'second'
                    if d == 0:
                        yield 'dt',a,'full',(p,b,1,r),'full'
                    for later in range(b+1,len(BETAS)):
                        if b >= 2 or later == b+1:
                            yield 'beta',a,'full',(p,later,d,r),'full'
                for r,s in combinations(range(REPS),2):
                    yield 'repeat',(p,b,d,r),'full',(p,b,d,s),'full'


def collect(n,folder):
    data = {}
    levels,changes = [],[]
    for task in range(TASKS):
        key = indices(task)
        p,b,d,r = key
        stem = folder/f't{task:03}'
        failure = ''
        try:
            meta = json.loads(stem.with_suffix('.json').read_text())
            failure = meta.get('failure','')
            if not failure:
                with np.load(stem.with_suffix('.npz')) as f:
                    data[key] = {group:{k[len(group)+1:]: f[k] for k in f.files
                                       if k.startswith(group+'_')} for group in GROUPS}
                    if not (f['qr_condition'] <= 1e8 and f['log_factor_min'] >= -300
                            and f['log_factor_max'] <= 300):
                        failure = 'numerical range'
        except (OSError,ValueError,KeyError) as exc:
            failure = type(exc).__name__
        for group in GROUPS:
            x = data.get(key,{}).get(group)
            for j,label in enumerate(LABELS):
                row = [task,*inputs(n,p),BETAS[b],DTS[d],r,group,label]
                if x is None:
                    levels.append(row+[None]*14+[failure])
                    continue
                vals = [x[field][k] for k in (j,j+4) for field in ('value','se','bias')]
                vals += [x['value'][8+j],x['se'][8+j],x['relative_g_se'][j],x['condition']]
                vals += [x[k][i,j,j] for k in ('ess','largest') for i in range(2)]
                levels.append(row+vals+[' | '.join(filter(None,[failure]+issues(x,j)))])
    for kind,a,ga,b,gb in comparisons():
        required = kind!='beta' or a[1]>=2
        for k in (0,1,2,3,5,6,7):
            delta = err = None
            status = 'missing'
            if a in data and b in data:
                x,y = data[a][ga],data[b][gb]
                delta = x['value'][k]-y['value'][k]
                err = np.hypot(x['se'][k],y['se'][k])
                cap = {'beta':.10,'dt':.10,'repeat':.15,'count':.20}[kind]
                allowance = .025 if kind in ('beta','dt') else 0
                status = 'ok' if (np.isfinite(err) and abs(delta)<=cap
                                  and abs(delta)<=4*err+allowance) else 'disagreement'
            changes.append([kind,required,*a,ga,*b,gb,AXES[k],delta,err,status])
    for name,header,rows in [
        ('levels','task N point V0 V1 h beta dt repeat group label energy energy_se energy_bias '
         'gap gap_se gap_bias phase phase_se relative_G_se condition ess_G ess_K max_G max_K issues',levels),
        ('changes','kind required p1 b1 d1 r1 group1 p2 b2 d2 r2 group2 axis delta se status',changes)]:
        with (folder/(name+'.csv')).open('x',newline='') as f:
            writer = csv.writer(f)
            writer.writerow(header.split())
            writer.writerows(rows)


if __name__ == '__main__':
    collect(int(sys.argv[1]),Path(sys.argv[2]))
