"""Read-only diagnostics for the fixed Ising point at variable N.

generic.py N MC_DIR ED_DIR NEW.json [OFFICIAL_N5.json]
generic.py test
No gate or production authorization. No Fock matrix or additional measurements.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

from compare import BETA, COLS, ENE, GROUPS, H, KEEP, SEED, V0, V1
from compare import check, jack, require, solve, verify_estimate


def parameters(n):
    require(2 <= n <= 31)  # intersection with the ED mask format
    q = 4*(n*H + V0/2*(n*n//4))
    return q, q-n*H, np.exp(BETA*(n*H))


def draws(n, b, r, stream):
    q,_,_ = parameters(n)
    seed = [stream,n,b,r]
    rng = np.random.Generator(np.random.PCG64(seed))
    return seed,rng.poisson(BETA[b]*q/2,(KEEP,2)),rng.integers(2,size=KEEP,dtype=np.int64)


def diagnostic(n, mc_path, ed_path):
    q,shift,restore = parameters(n)
    mc = json.loads((mc_path/'summary.json').read_text())
    ed = json.loads((ed_path/'reference.json').read_text())
    require(ed['valid'] is True and mc['columns']==COLS[:9] and mc['method']=='even-poisson-v1')
    check([ed[k] for k in ('N','h','V0','V1')],[n,H,V0,V1],0)
    check(ed['beta'],BETA,0)
    check([mc['groups'],mc['per_group'],mc['seed']],[GROUPS,KEEP,SEED],0)
    require(mc['rng']=='PCG64' and len(mc['levels'])==len(BETA))
    s = (len(BETA),GROUPS,KEEP)
    with np.load(mc_path/'raw.npz',allow_pickle=False) as d:
        for key,val in dict(N=n,h=H,v0=V0,v1=V1,q=q,shift=shift).items():
            check([mc[key],d[key].item()],[val,val],0)
        check(d['beta'],BETA,0)
        check(d['restore'],restore)
        streams = d['seeds'],d['orders'],d['labels']
        for a,shape in zip(streams,(s[:2]+(4,),s+(2,),s)):
            require(a.shape==shape and a.dtype==np.int64)
        for b,r in np.ndindex(s[:2]):
            for a,expected in zip(streams,draws(n,b,r,SEED)):
                check(a[b,r],expected,0)
        x = np.stack((d['G'],d['K']),axis=3)
    require(x.shape==s+(2,2,2) and x.dtype==np.float64)
    check(x,x.swapaxes(-1,-2),0)
    x = x.astype(np.longdouble).mean(axis=2)
    levels = []
    for i,row in enumerate(mc['levels']):
        check(row['beta'],BETA[i],0)
        check(row['restore'],restore[i])
        group = x[i]*restore[i]
        check(group.mean(axis=0),[row['G_abs'],row['K_abs']])
        y,leave,stats = jack(group)
        verify_estimate(row['estimate'],y)
        require(len(row['leave_one'])==GROUPS)
        for a,z in zip(row['leave_one'],leave):
            verify_estimate(a,z)
        ok = row['estimate'] is not None and all(a is not None for a in row['leave_one'])
        require(row['status']==('ok' if ok else 'failed'))
        a = solve([ed['G_absolute'][i],ed['K_absolute'][i]])
        if a is not None and a[9]>=1e-8:
            check(a[6:8],ed['finite'][i],2e-6)
        e,f = ed['finite'][i]
        result = dict(beta=BETA[i],status=row['status'],finite_ed=[e,f,f-e])
        if ok:
            check(stats[0][:9],row['se'],2e-6)
            result.update(estimate=y,se=stats[0],bias=stats[1],delta=y[ENE]-result['finite_ed'])
        levels.append(result)
    e,f = ed['energies']
    return dict(N=n,diagnostic_only=True,columns=COLS,target=[e,f,f-e],levels=levels)


def equivalent(report, official):
    require(report['N']==5 and report['columns']==official['columns'])
    check(report['target'],official['target'])
    require(len(official['levels'])==len(BETA))
    for a,b in zip(report['levels'],official['levels']):
        check(a['beta'],b['beta'],0)
        check(a['finite_ed'],b['finite_reference'][ENE])
        require(('estimate' in a)==('estimate' in b))
        if 'estimate' in a:
            for key in ('estimate','se','bias'):
                check(a[key],b[key])
            check(a['delta'],b['finite_difference'][ENE])


def test():
    # Distinct synthetic stream and manufactured energy pencil. No pilot draws.
    for n in (2,4,5):
        q,shift,restore = parameters(n)
        check(q-shift,n*H)
        check(restore,[math.exp(t*n*H) for t in BETA])
        seed,k,j = draws(n,0,0,123)
        require(seed==[123,n,0,0] and k.shape==(KEEP,2) and j.shape==(KEEP,))
        g = np.diag([1.,2.])
        check(solve([g,g@np.diag([-n,n])])[ENE],[-n,n,2*n])
    require(not np.array_equal(draws(2,0,0,123)[1],draws(4,0,0,123)[1]))


if __name__ == '__main__':
    if sys.argv[1:]==['test']:
        test()
    else:
        require(len(sys.argv) in (5,6))
        n = int(sys.argv[1])
        mc_dir,ed_dir,out = map(Path,sys.argv[2:5])
        require(not out.exists())
        report = diagnostic(n,mc_dir,ed_dir)
        if len(sys.argv)==6:
            equivalent(report,json.loads(Path(sys.argv[5]).read_text()))
        data = json.dumps(report,allow_nan=False,default=lambda a:a.tolist())
        with out.open('x',encoding='utf8') as f:
            f.write(data+'\n')
