"""MC-only final summaries. Report chains individually, including failed slots."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from pqmc import indices, TASKS, BETAS, DTS, CHAINS, LABELS, AXES, BLOCK, inputs, N

GROUPS = ('first','second','full')
TARGETS = [0,1,2,3,5,6,7]


def issues(meta, x, group):
    flags = []
    v,se = x['value'],x['se']
    if not .1 <= meta['acceptance'] <= .95:
        flags.append('acceptance')
    if not np.all(x['g'] <= BLOCK/4):
        flags.append('mixing')
    if not (np.all(x['snr'] >= 5) and np.all(v[8:12]-3*se[8:12] >= .1)):
        flags.append('sign or denominator')
    if not x['condition'] <= 1e8 or not x['metric_min'] > 0:
        flags.append('metric')
    if not (np.isfinite(v).all() and np.isfinite(se).all()):
        flags.append('unsupported estimate')
    if not (np.all(se[12:28] <= .025) and np.all(se[28:] <= .25)):
        flags.append('matrix precision')
    for k in TARGETS:
        if not (0 < se[k] <= (.15 if group=='full' else .22)
                and abs(x['bias'][k]) <= .5*se[k] and x['max_delete'][k] <= .8*se[k]):
            flags.append(AXES[k])
    return '; '.join(flags)


def contrasts():
    for t in range(TASKS):
        p,b,d,c = indices(t)
        yield 'count', t,'first',t,'second'
        if d == 0:
            yield 'dt',t,'full',t+CHAINS,'full'
        if b+1 < len(BETAS):
            yield 'beta',t,'full',t+CHAINS*len(DTS),'full'
        for other in range(c+1,CHAINS):
            yield 'start',t,'full',t+other-c,'full'


def write(folder,name,header,rows):
    with (folder/name).open('x',newline='') as f:
        writer = csv.writer(f)
        writer.writerow(header.split())
        writer.writerows(rows)


def collect(folder):
    rows,checks,spread = [],[],[]
    data = {}
    for t in range(TASKS):
        p,b,d,c = indices(t)
        try:
            meta = json.loads((folder/f't{t:03}.json').read_text())
            failure = meta.get('failure')
            if not failure:
                with np.load(folder/f't{t:03}.npz') as f:
                    data[t] = {g:{k[len(g)+1:]:f[k] for k in f.files if k.startswith(g+'_')}
                               for g in GROUPS}
        except (OSError,ValueError) as exc:
            failure = type(exc).__name__
        for group in GROUPS:
            for j,label in enumerate(LABELS):
                row = [t,*inputs(N,p),BETAS[b],DTS[d],c,'hot' if c%2 else 'cold',group,label]
                if t not in data:
                    rows.append(row+[None]*15+[failure])
                    continue
                x = data[t][group]
                vals = [x[k][i] for i in (j,4+j,8+j) for k in ('value','se','bias')]
                rows.append(row+vals+[x['value'][12+5*j],x['value'][28+5*j],
                                      meta['acceptance'],x['g'].max(),x['ess'].min(),
                                      x['condition'],issues(meta,x,group)])
    for kind,a,ga,b,gb in contrasts():
        for k in TARGETS:
            delta,err,status = None,None,'missing'
            if a in data and b in data:
                u,v = data[a][ga],data[b][gb]
                delta = u['value'][k]-v['value'][k]
                err = np.hypot(u['se'][k],v['se'][k])
                if kind == 'beta':
                    status = 'descriptive'
                else:
                    cap = dict(count=.60,start=.45,dt=.35)[kind]
                    limit = 4*err+(.05 if kind=='dt' else 0)
                    status = 'ok' if np.isfinite(err) and abs(delta)<=min(cap,limit) else 'disagreement'
            checks.append([kind,a,ga,b,gb,AXES[k],delta,err,status])
    for t in range(0,TASKS,CHAINS):
        for k in TARGETS:
            group = [data[i]['full'] for i in range(t,t+CHAINS) if i in data]
            if len(group) != CHAINS:
                spread.append([t,AXES[k],None,None,'missing'])
                continue
            sd = np.std([x['value'][k] for x in group],ddof=1)
            rms = np.sqrt(np.mean([x['se'][k]**2 for x in group]))
            spread.append([t,AXES[k],sd,rms,'ok' if sd<=2*rms else 'disagreement'])
    write(folder,'levels.csv','task N point V0 V1 h beta dt chain start group label '
          'energy se bias gap gap_se gap_bias phase phase_se phase_bias G_norm K_norm '
          'accept max_g min_ess condition issues',rows)
    write(folder,'changes.csv','kind task1 group1 task2 group2 axis delta se status',checks)
    write(folder,'spread.csv','first_task axis chain_sd rms_block_se status',spread)


if __name__ == '__main__':
    collect(Path(sys.argv[1]))
