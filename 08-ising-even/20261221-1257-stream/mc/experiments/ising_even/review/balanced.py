"""Sealed two-size comparison. Launch only after external independent input locks.

balanced.py test [N]                       synthetic, N defaults to 5
balanced.py compare N MC_DIR ED_DIR NEW_DIR
A scientific failure writes 'stop'. Exceptions, missing gates or bad locks
are operational failures. Only externally verified 'pass' permits escalation.
"""
import json
import math
import os
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.stats import t

from compare import (ALPHA, BETA, COLS, CRIT, ENE, GROUPS, H, HALF_CRIT, KEEP,
                     V0, V1, check, require, solve)


SEED = 0x95B71E6D
# First 11 entries = original normalization, with roots from the balanced
# pencil. The balanced trace uses the shifted propagator (no restore factor).
NAMES = COLS + ['B_'+s for s in COLS[:6]] + ['B_lambda_min', 'B_trace_shifted']
RANK = [9,17]
# Approximate simultaneous Student allowances over both sizes, both
# estimators, finite targets, half contrasts, rank margins, changes and
# budgets. Retain the tighter v1 discrepancy ceilings as practical vetoes.
TESTS = 2*2*(len(BETA)*(2*len(NAMES)+2)+6)
FULL, HALF = t.isf(ALPHA/(2*TESTS), [GROUPS-1,GROUPS//2-1])
LD = np.longdouble


def determinants(n):
    return [c for c in combinations(range(2*n), n)
            if sum(i//2 for i in c)==n*(n-1)//2 and sum(c)%2==0]


def fock(n, h, v0, v1, *, dense_update=False):
    """M=0, X=+ determinants. Rotate and antisymmetrize each up/down pair."""
    basis = determinants(n)
    minus = np.array([sum(i%2 for i in c) for c in basis])
    ham = np.diag(LD(h)*(2*minus-n))
    for total in range(2*n-1):
        i = np.arange(max(0,total+1-n), min(total+1,n))
        y = np.sqrt(np.array([math.comb(n-1,a)*math.comb(n-1,total-a) for a in i],dtype=LD))
        for v,p in ((v0,y),(v1,y*(2*i-total))):
            if not p.any():
                continue
            w = dict(zip(i,p/np.sqrt(p@p)))
            rows = {}
            for k,c in enumerate(basis):
                for s,r in combinations(range(n),2):
                    a,b = c[s],c[r]
                    if a//2+b//2 != total:
                        continue
                    key = tuple(z for z in c if z not in (a,b))
                    amp = ((-1)**(b%2)*w[a//2] - (-1)**(a%2)*w[b//2])/2
                    rows.setdefault(key,np.zeros(len(basis),dtype=LD))[k] = (-1)**(s+r-1)*amp
            for u in rows.values():
                if dense_update:  # Original algorithm for the small synthetic cross-check.
                    ham += v*np.outer(u,u)
                else:
                    nz = np.flatnonzero(u)
                    ham[np.ix_(nz,nz)] += v*np.outer(u[nz],u[nz])
    trial = np.zeros((len(basis),2),dtype=LD)
    trial[minus==0,0] = 1
    single = np.array([len({i//2 for i in c})==n for c in basis])
    trial[single & (minus==2),1] = 1/np.sqrt(LD(math.comb(n,2)))
    check(trial.T@trial,np.eye(2))
    return ham,trial


def verify_draws(seed, beta, q, tilt, u, orders, weights):
    # Use the upper 48 bits of the generator directly and a recurrence for
    # the two untruncated Poisson laws, independent of the production CDF.
    bits = np.random.PCG64(seed).random_raw(KEEP) >> 16
    check(u,(np.arange(KEEP)+(bits.astype(float)+0.5)/2**48)/KEEP,0)
    m = orders.sum(axis=-1)
    require(((orders>=0)&(orders<1024)).all())  # well beyond the last 48-bit stratum quantile
    check(orders[:,0],m//2,0)
    rates = LD(beta)*np.array([q,q-tilt],dtype=LD)
    pmf = np.empty((m.max()+1,2),dtype=LD)
    pmf[0] = np.exp(-rates)
    pmf[1:] = rates/np.arange(1,len(pmf),dtype=LD)[:,None]
    np.cumprod(pmf,axis=0,out=pmf)
    mixture = pmf.mean(axis=1)
    cdf = np.r_[LD(0),np.cumsum(mixture)]
    require(((cdf[m]<u)&(u<=cdf[m+1])).all())
    check(weights,pmf[m,0]/mixture[m],2e-13)


def audit_moments(ham, trial, q, shift, a, b, orders, weights, x):
    # Householder QR from the deterministic anchor, positive R diagonal.
    r = (LD(shift)*np.eye(len(ham))-ham)/q
    anchor = np.linalg.matrix_power(r,int(a))@trial
    tri = np.linalg.qr(anchor.astype(float),mode='r')
    tri *= np.sign(tri.diagonal())[:,None]
    require(b[1,0]==0 and (b.diagonal()>0).all())
    check(b,np.linalg.inv(tri),2e-10)
    # Different split from production. Damp both sides before contracting
    # so cancellation in the small direction does not scale as kappa(G).
    v = np.column_stack([trial,trial@b])
    m = orders.sum(axis=-1)
    for j in np.unique(m):
        left = np.linalg.matrix_power(r,int(j//3))@v
        y = np.linalg.matrix_power(r,int(j-j//3))@v
        z = ham@y
        exact = []
        for sl in (slice(2),slice(2,4)):
            exact.extend([left[:,sl].T@y[:,sl],left[:,sl].T@z[:,sl]])
        expected = weights[m==j,None,None,None]*np.array(exact)
        observed = x[m==j]
        scale = np.max(abs(expected),axis=(-1,-2),keepdims=True)
        require((abs(observed-expected) <= 2e-11*np.maximum(scale,1e-18)).all())


def raw(n, path, ham, trial):
    q = 4*(n*H+V0/2*(n*n//4))
    shift = q-n*H
    tilt = 4*H+(2*n-3)*V1/2
    restore = np.exp(BETA*(n*H))
    mc = json.loads((path/'summary.json').read_text())
    require(mc['method']=='even-balanced-v2' and mc['rng']=='PCG64'
            and mc['columns']==COLS[:9] and len(mc['levels'])==len(BETA))
    require(0<mc['kernel_seconds']<=mc['initialized_seconds']<math.inf)
    require(min(mc['cache_seconds'],mc['preconditioner_seconds'])>=0 and
            mc['cache_seconds']+mc['preconditioner_seconds']<=mc['kernel_seconds'])
    check([mc[k] for k in ('groups','per_group','seed')],[GROUPS,KEEP,SEED],0)
    s = (len(BETA),GROUPS,KEEP)
    with np.load(path/'raw.npz',allow_pickle=False) as d:
        for k,val in dict(N=n,h=H,v0=V0,v1=V1,q=q,shift=shift).items():
            check([mc[k],d[k].item()],[val,val],0)
        check(d['beta'],BETA,0)
        check(d['restore'],restore)
        def read(k,shape,dtype):
            arr = d[k]
            require(arr.shape==shape and arr.dtype==dtype and np.isfinite(arr).all())
            return arr
        seeds = read('seeds',s[:2]+(4,),np.int64)
        orders = read('orders',s+(2,),np.int64)
        anchor = read('anchor',s[:1],np.int64)
        check(anchor,np.floor(BETA*q/2+0.5),0)
        b = read('B',s[:1]+(2,2),float)
        u,w = (read(k,s,float) for k in ('u','weights'))
        x = np.stack([read(k,s+(2,2),float) for k in ('G','K','GB','KB')],axis=3)
    check(x,x.swapaxes(-2,-1),0)
    for i,j in np.ndindex(s[:2]):
        seed = [SEED,n,i,j]
        check(seeds[i,j],seed,0)
        verify_draws(seed,BETA[i],q,tilt,u[i,j],orders[i,j],w[i,j])
    for i in range(len(BETA)):
        audit_moments(ham,trial,q,shift,anchor[i],b[i],orders[i],w[i],x[i])
    x = x.astype(LD).mean(axis=2)
    x[:,:,:2] *= restore[:,None,None,None,None]
    return mc['levels'],x,b,restore


class Singular(Exception):
    """Scientific failure. No substitution, clipping or group removal."""


def pair(m):
    r,b = solve(m[:2]),solve(m[2:])
    if r is None or b is None:
        raise Singular()
    check(r[ENE],b[ENE],2e-6)
    return np.r_[r[:6],b[ENE],r[9:],b[:6],b[9:]]


def kappa(y):
    z = y[...,RANK]
    return (1-z)/z


def conditioning(y):
    # Compare the two bases on exactly the same data, including each deletion.
    k = kappa(y)
    return np.concatenate((k,k[...,1:]/k[...,:1]),axis=-1)


def jack(y, leave):
    n = len(leave)
    center = leave.mean(axis=0)
    delta = leave-center
    cov = (n-1)/n*(delta.T@delta)
    return dict(estimate=y,leave=leave,se=np.sqrt(cov.diagonal()),
                bias=(n-1)*(center-y),covariance=cov)


def nested(x):
    n = len(x)
    total = x.sum(axis=0)
    y = pair(total/n)
    leave = np.array([pair((total-row)/(n-1)) for row in x])
    inner = np.zeros_like(leave)
    worst = np.maximum(conditioning(y),conditioning(leave).max(axis=0))
    for i,j in combinations(range(n),2):
        z = pair((total-x[i]-x[j])/(n-2))
        worst = np.maximum(worst,conditioning(z))
        inner[i] += z
        inner[j] += z
    base = jack(y,leave)
    corrected = leave-(n-2)*(inner/(n-1)-leave)
    return base,jack(y-base['bias'],corrected),worst


def verify_summary(row, p, c, worst):
    # Check internal covariance as well as the independent long-double replay.
    check([row['raw_condition'],row['condition']],kappa(p['estimate']),2e-6)
    check([row['max_raw_condition'],row['max_condition']],worst[:2],2e-6)
    for prefix,est in (('',p),('corrected_',c)):
        check(row[prefix+'leave_one'],est['leave'][:,:9],2e-9)
        check(row['corrected' if prefix else 'estimate'],est['estimate'][:9],2e-9)
    check(row['bias'],p['bias'][:9],2e-9)
    check(row['covariance'],c['covariance'][:9,:9],2e-9)
    check(row['se'],c['se'][:9],2e-9)
    reported = np.asarray(row['corrected_leave_one'])
    cov = np.cov(reported.T,ddof=0)*(GROUPS-1)
    check(row['covariance'],cov)
    check(row['se'],np.sqrt(cov.diagonal()))
    check(row['bias'],(np.mean(row['leave_one'],axis=0)-row['estimate'])*(GROUPS-1))
    check(row['corrected'],np.subtract(row['estimate'],row['bias']))


def assess(stat, halves, ref):
    a,b = halves
    y,se,bias = (stat[k] for k in ('estimate','se','bias'))
    floor = 2e-10*np.maximum(1,abs(ref))
    floor[ENE] = 2e-6*np.maximum(1,abs(ref[ENE]))
    allowance = FULL*se+abs(bias)+floor
    half_delta = a['estimate']-b['estimate']
    half_se = np.hypot(a['se'],b['se'])
    margin = abs(a['bias'])+abs(b['bias'])+2*floor
    issues = []
    def flag(name, mask):
        issues.extend(name+'_'+NAMES[i] for i in np.flatnonzero(mask))
    flag('FINITE_MISMATCH',abs(y-ref)>CRIT*se+abs(bias)+floor)
    flag('LARGE_BIAS',abs(bias)>se+floor)
    flag('HALF_MISMATCH',abs(half_delta)>HALF_CRIT*half_se+margin)
    if (y[RANK]<=allowance[RANK]).any():
        issues.append('METRIC_RANK')
    return dict(estimate=y,se=se,bias=bias,finite_difference=y-ref,issues=issues,
                error_allowance=allowance,half_delta=half_delta,half_se=half_se,
                half_allowance=HALF*half_se+margin,half_limit=HALF_CRIT*half_se+margin,
                finite_limit=CRIT*se+abs(bias)+floor)


def level(i, x, row, ref, restore):
    check(row['beta'],BETA[i],0)
    check(row['restore'],restore)
    check([row['G_abs'],row['K_abs']],x.mean(axis=0)[:2])
    issues = []
    out = dict(beta=BETA[i],issues=issues,finite_reference=ref,
               reference_condition=kappa(ref))
    require(row['status'] in ('failed','ok'))
    if row['status']!='ok':
        issues.append('MC_SOLVE')
        return out
    try:
        p,c,worst = nested(x)
        verify_summary(row,p,c,worst)
        h0,h1 = (nested(x[j::2]) for j in range(2))
    except Singular:
        issues.append('SINGULAR')
        return out
    all_worst = np.maximum.reduce([conditioning(ref),worst,h0[2],h1[2]])
    out.update(condition=kappa(p['estimate']),worst_condition=all_worst[:2],
               worst_balanced_over_raw=all_worst[2])
    if all_worst[0]>1e8 or all_worst[1]>10:
        issues.append('CONDITION')
    if i==len(BETA)-1 and all_worst[2]>0.1:
        issues.append('NO_TENFOLD_IMPROVEMENT')
    for j,(name,stat) in enumerate([('pooled',p),('corrected',c)]):
        out[name] = assess(stat,(h0[j],h1[j]),ref)
        issues.extend(name+'_'+issue for issue in out[name]['issues'])
    return out


def reference(n, ed, ham, trial, transform, restore):
    require(ed['valid'] is True)
    check([ed[k] for k in ('N','h','V0','V1')],[n,H,V0,V1],0)
    check(ed['beta'],BETA,0)
    e = np.asarray(ed['energies'])
    require(e.shape==(2,) and np.isfinite(e).all() and e[0]<=e[1])
    target = np.r_[e,e[1]-e[0]]
    w = np.asarray(ed['weights'])
    require(w.shape==(len(BETA),2) and ((w>=0)&(w<=1+1e-9)).all())
    mult = ed['multiplicities']
    require(len(mult)==2 and all(type(n)==int and n>0 for n in [*mult,ed['global_multiplicity_M0']]))
    require(np.isfinite(ed['global_ground']) and ed['global_ground']<=e[0]+1e-8)
    diag = ed['diagnostics']
    for key in ('G','K','G_absolute','K_absolute','finite','gram_min'):
        a = np.asarray(diag[key] if key=='gram_min' else ed[key])
        tail = {'finite':(2,),'gram_min':()}.get(key,(2,2))
        require(a.shape==(len(BETA),)+tail and np.isfinite(a).all())
    # L=0 copies = dimension at M=0 less dimension at M=1.
    dim1 = sum(sum(c)%2==0 and sum(i//2 for i in c)==n*(n-1)//2+1
               for c in combinations(range(2*n),n))
    check([diag['dim_M0_plus'],diag['dim_scalar']],[len(ham),len(ham)-dim1],0)
    for k in ('support_singular_values','trial_weights'):
        a = np.asarray(diag[k])
        require(a.shape==((2,) if k.startswith('support') else (2,2))
                and ((a>=0)&(a<=1+1e-9)).all())
    residuals = np.array([ed['global_residual'],diag['angular_residual'],diag['eigen_residual'],
                          diag['orthogonality'],*diag['gevp_residual']])
    require(residuals.shape==(4+len(BETA),) and ((0<=residuals)&(residuals<=1e-9)).all())
    ref = []
    for i,beta in enumerate(BETA):
        m = np.array([ed[k][i] for k in ('G_absolute','K_absolute')])
        check(m,m.swapaxes(1,2))
        check([ed[k][i] for k in ('G','K')],m/m[0].trace())
        # Independent direct matrix exponential in the larger M=0,X=+
        # basis avoids cancellation when checking balanced off-diagonals.
        prop = expm(np.asarray(-beta/2*(ham+n*H*np.eye(len(ham))),dtype=float))
        v = prop@trial
        check(m,restore[i]*np.array([v.T@v,v.T@ham@v]),2e-10)
        v = v@transform[i]
        z = pair([*m,v.T@v,v.T@ham@v])
        check(z[9],diag['gram_min'][i])
        check(z[6:8],ed['finite'][i],2e-6)
        z[6:8] = ed['finite'][i]  # independent SVD Ritz values
        require((z[6:8]>=e-1e-9).all() and z[7]>=z[6])
        z[8] = z[7]-z[6]
        ref.append(z)
    return target,w,np.array(ref)


def decide(n, levels, ed, target, w, ref):
    gap = target[2]
    budget = 0.10*gap
    projection = ref[:,ENE]-target
    issues = []
    result = dict(N=n,levels=levels,columns=NAMES,issues=issues,target=target,
                  groups=GROUPS,per_group=KEEP,seed=SEED,weights=w,
                  projection_bias=projection,budget=budget,tests=TESTS,
                  critical=FULL,half_critical=HALF,legacy_critical=CRIT,legacy_half=HALF_CRIT,
                  global_ground=ed['global_ground'],multiplicities=ed['multiplicities'],
                  global_multiplicity_M0=ed['global_multiplicity_M0'])
    if target[0]-ed['global_ground']>1e-8:
        issues.append('SECTOR_ONLY')
    if ed['multiplicities'][0]!=1 or gap<=1e-8:
        issues.append('GROUND_CLUSTER')
    if np.min(w[-1])<0.90:
        issues.append('LOW_OVERLAP')
    if np.max(abs(projection[-1]))>budget:
        issues.append('PROJECTION_BIAS')
    prev,last = levels[-2:]
    for name in ('pooled','corrected'):
        if name not in last or name not in prev:
            issues.append(name+'_MISSING')
            continue
        a,b = prev[name],last[name]
        delta = b['estimate'][ENE]-target
        bound = abs(b['finite_difference'][ENE])+b['error_allowance'][ENE]+abs(projection[-1])
        change = (b['estimate']-a['estimate'])[ENE]
        noise = np.hypot(a['se'],b['se'])[ENE]
        margin = sum((r['error_allowance']-FULL*r['se'])[ENE] for r in (a,b))
        drift = abs(change)+FULL*noise+margin
        result[name] = dict(total_error_budget_used=bound,delta_to_target=delta,
                            change=change,change_se=noise,drift_bound=drift)
        if np.max(bound)>budget:
            issues.append(name+'_ACCURACY')
        if np.max(drift)>budget:
            issues.append(name+'_BETA_DRIFT')
    result['passed'] = not issues and not any(row['issues'] for row in levels)
    return result


def compare(n, mc_dir, ed_dir):
    ham,trial = fock(n,H,V0,V1)
    rows,x,transform,restore = raw(n,mc_dir,ham,trial)
    ed = json.loads((ed_dir/'reference.json').read_text())
    target,w,ref = reference(n,ed,ham,trial,transform,restore)
    levels = [level(i,x[i],rows[i],ref[i],restore[i]) for i in range(len(BETA))]
    return decide(n,levels,ed,target,w,ref)


def publish(out, report):
    encoded = json.dumps(report,allow_nan=False,default=lambda a:a.tolist())+'\n'
    with (out/'report.json').open('x',encoding='utf8') as f:
        f.write(encoded)
    require((out/'report.json').read_text(encoding='utf8')==encoded)
    with (out/'gate').open('x',encoding='ascii') as f:
        f.write('pass\n' if report['passed'] else 'stop\n')


def test(n):
    from scipy.special import pdtr
    from tempfile import TemporaryDirectory

    def rejected(fn,*args):
        try:
            fn(*args)
        except (ValueError,Singular):
            return
        raise AssertionError('invalid synthetic input accepted')

    h,v0,v1,q = 0.25,1.25,0.75,32.
    ham,trial = fock(n,h,v0,v1)
    off = -1/math.sqrt(math.comb(n,2))
    pp = 1-4*(n-2)/(n*(n-1))
    k0 = (2*n-3)*v1/2*np.array([[1.,off],[off,pp]])-h*np.diag([n,n-4])
    check(trial.T@ham@trial,k0)
    orders = np.array([[[0,0],[1,1]]])
    z = ((q-n*h)*trial-ham@trial)/q
    x = np.array([[[np.eye(2),k0]*2,[z.T@z,z.T@ham@z]*2]])
    args = ham,trial,q,q-n*h,0,np.eye(2),orders,np.ones((1,2))
    audit_moments(*args,x)
    rejected(audit_moments,*args,x+0.01)
    seed = [123,n,1,7]
    d = np.random.Generator(np.random.PCG64(seed)).integers(2**48,size=KEEP,dtype=np.int64)
    u = (np.arange(KEEP)+(d+0.5)*2**-48)/KEEP
    j = np.arange(80)
    m = np.searchsorted((pdtr(j,8.)+pdtr(j,6.))/2,u)
    w = 2/(1+np.exp(2+m*np.log(0.75)))
    o = np.column_stack([m//2,(m+1)//2])
    verify_draws(seed,0.25,q,8.,u,o,w)
    rejected(verify_draws,seed,0.25,q,8.,u,o,w*1.01)

    # Known nonorthogonal scaling with identical roots and a deterministic
    # bias check for a reciprocal mean. Test both acceptance and veto paths.
    scale = 1+np.arange(GROUPS)/64
    pencil = np.array([np.diag(v) for v in ([1,1/128],[-3,1/128],[1,2],[-3,2])])
    x = (scale[:,None,None,None]*pencil).astype(LD)
    p,c,worst = nested(x)
    check(worst,[128,2,2/128])
    check(p['estimate'][ENE],[-3,1,4])
    check(c['se'][9],0)
    check(c['se'][10],scale.std(ddof=1)/np.sqrt(GROUPS)*129/128)
    z = x.copy()
    z[:,1,0,0] += 1
    z[:,3,0,0] += 1
    a,b,_ = nested(z)
    bias = (GROUPS-1)*(((GROUPS-1)/(scale.sum()-scale)).mean()-1/scale.mean())
    check(a['bias'][6],bias)
    require(0<abs(b['bias'][6])<bias)
    rejected(pair,np.ones_like(pencil))

    def synthetic(i):
        row = dict(beta=BETA[i],restore=1.,status='ok',raw_condition=128,condition=2,
                   max_raw_condition=128,max_condition=2,G_abs=x[:,0].mean(axis=0),
                   K_abs=x[:,1].mean(axis=0),estimate=p['estimate'][:9],
                   leave_one=p['leave'][:,:9],bias=p['bias'][:9],corrected=c['estimate'][:9],
                   corrected_leave_one=c['leave'][:,:9],se=c['se'][:9],
                   covariance=c['covariance'][:9,:9])
        result = level(i,x,row,p['estimate'],1.)
        rejected(verify_summary,dict(row,condition=1.),p,c,worst)
        return result

    levels = [synthetic(i) for i in range(len(BETA))]
    ed = dict(global_ground=-3.,global_multiplicity_M0=1,multiplicities=[1,1])
    ref = np.tile(p['estimate'],(len(BETA),1))
    params = n,levels,ed,np.array([-3.,1.,4.])
    for expect,word in [(True,'pass'),(False,'stop')]:
        report = decide(*params,np.full((len(BETA),2),int(expect)),ref)
        require(report['passed'] is expect)
        with TemporaryDirectory() as directory:
            out = Path(directory)
            publish(out,report)
            require((out/'gate').read_text()==word+'\n')
            saved = json.loads((out/'report.json').read_text())
            require(saved['passed'] is expect)
            for row in saved['levels']:
                for name in ('pooled','corrected'):
                    for key in ('estimate','bias','se','finite_difference'):
                        require(len(row[name][key])==len(NAMES))
    levels[0]['issues'].append('synthetic fault')
    require(not decide(*params,np.ones((len(BETA),2)),ref)['passed'])


if __name__ == '__main__':
    os.umask(0o077)
    np.seterr(divide='raise',invalid='raise',over='raise')
    require(np.finfo(LD).nmant>=63)
    n = int(sys.argv[2]) if len(sys.argv)>2 else 5
    require(n in (5,6))
    if len(sys.argv) in (2,3) and sys.argv[1]=='test':
        test(n)
    else:
        require(len(sys.argv)==6 and sys.argv[1]=='compare')
        mc_path,ed_path,out = map(Path,sys.argv[3:])
        require(out.is_absolute())
        out.mkdir(mode=0o700)
        publish(out,compare(n,mc_path,ed_path))
