"""Sealed N=5 pilot. Run only on compute node, after separate locks.

compare MC_DIR ED_DIR NEW.json is silent even on a negative scientific result.
test uses synthetic couplings and 2x2 matrices only. No fallback or beta selection.
"""
import json
import math
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.stats import t


N, H, V0, V1 = 5, 3.160, 9.5, 2.0
BETA = np.array([0.4, 0.8, 1.2])
GROUPS, KEEP, SEED = 32, 16, 0xC6F24D17
Q = 4 * (N*H + V0/2 * (N*N//4))
SHIFT = Q - N*H
RESTORE = np.exp(BETA * (N*H))
COLS = ['G00','G01','G11','K00','K01','K11','E0','E1','gap','lambda_min','trG_abs']
ENE = slice(6, 9)
# Approximate Student comparisons, Bonferroni 5% over 3 times x (11 finite
# targets + 11 disjoint half-stream contrasts + 1 rank) + 3 changes + 3 budgets.
ALPHA, TESTS = 0.05, 75
CRIT, HALF_CRIT = t.isf(ALPHA/(2*TESTS), [GROUPS-1, GROUPS//2-1])


def require(ok):
    if not ok:
        raise ValueError('audit failed')


def check(a, b, tol=2e-12):
    a, b = np.asarray(a), np.asarray(b)
    require(a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all()
            and np.allclose(a, b, atol=tol, rtol=tol))


def audit_draws(x, orders, labels, h, v0, v1, q, shift):
    # Independent spin-x Fock products at the realized orders only. Build
    # every antisymmetrized pair amplitude by rotating each up/down creator.
    basis = [c for c in combinations(range(2*N), N) if sum(i//2 for i in c)==N*(N-1)//2
             and sum(c)%2==0]
    minus = np.array([sum(i%2 for i in c) for c in basis])
    ham = np.diag(h*(2*minus-N))
    for total in range(2*N-1):
        i = np.arange(max(0,total+1-N), min(total+1,N))
        y = np.sqrt([math.comb(N-1,a)*math.comb(N-1,total-a) for a in i])
        for v, p in ((v0,y),(v1,y*(2*i-total))):
            if not p.any():
                continue
            w = dict(zip(i, p/np.linalg.norm(p)))
            rows = {}
            for k,c in enumerate(basis):
                for s,r in combinations(range(N),2):
                    a,b = c[s],c[r]
                    if a//2+b//2 != total:
                        continue
                    key = tuple(z for z in c if z not in (a,b))
                    amp = ((-1)**(b%2)*w[a//2] - (-1)**(a%2)*w[b//2])/2
                    rows.setdefault(key, np.zeros(len(basis)))[k] = (-1)**(s+r-1)*amp
            for u in rows.values():
                ham += v*np.outer(u,u)
    trial = np.zeros((len(basis),2))
    trial[minus==0,0] = 1
    single = np.array([len({i//2 for i in c})==N for c in basis])
    trial[single & (minus==2),1] = 1/math.sqrt(math.comb(N,2))
    check(trial.T@trial, np.eye(2))
    R = (shift*np.eye(len(basis)) - ham)/q
    for index in np.ndindex(labels.shape):
        left,right = (np.linalg.matrix_power(R,int(n))@trial for n in orders[index])
        mask = (minus//2 % 2)==labels[index]
        g = left[mask].T@right[mask]
        k = left[mask].T@(ham@right)[mask] + (ham@left)[mask].T@right[mask]
        check(x[index], [g+g.T, (k+k.T)/2], 2e-11)


def raw(path):
    with np.load(path/'raw.npz', allow_pickle=False) as d:
        for key,value in dict(N=N,h=H,v0=V0,v1=V1,q=Q,shift=SHIFT,
                              beta=BETA,restore=RESTORE).items():
            check(d[key], value)
        s = (3,GROUPS,KEEP)
        orders, labels, seeds = d['orders'],d['labels'],d['seeds']
        for a,shape in ((orders,s+(2,)),(labels,s),(seeds,s[:2]+(4,))):
            require(a.shape == shape and a.dtype == np.int64)
        for b,r in np.ndindex(s[:2]):
            seed = [SEED,N,b,r]
            rng = np.random.Generator(np.random.PCG64(seed))
            check(seeds[b,r], seed, 0)
            check(orders[b,r], rng.poisson(BETA[b]*Q/2,size=(KEEP,2)), 0)
            check(labels[b,r], rng.integers(2,size=KEEP,dtype=np.int64), 0)
        g,k = d['G'],d['K']
        for a in (g,k):
            require(a.shape == s+(2,2) and a.dtype == np.float64)
            check(a,a.swapaxes(-1,-2),0)
        x = np.stack((g,k), axis=3)
    audit_draws(x,orders,labels,H,V0,V1,Q,SHIFT)
    return x.astype(np.longdouble).mean(axis=2)


def solve(m):
    """Independent 2x2 roots after a diagonal Rayleigh shift."""
    g,k = np.asarray(m, dtype=np.longdouble)
    tr = g.trace()
    a,b,c = g[0,0],g[0,1],g[1,1]
    d = a*c-b*b
    if tr <= 0 or d <= 0:
        return None
    big = (tr+np.hypot(a-c,2*b))/2
    j = int(c>a)
    mu = k[j,j]/g[j,j]
    z = k-mu*g
    lin = z[1-j,1-j]*g[j,j]-2*b*z[0,1]
    rad = np.hypot(lin,2*np.sqrt(d)*z[0,1])
    e0,e1 = mu+(lin-rad)/(2*d),mu+(lin+rad)/(2*d)
    return np.array([a/tr,b/tr,c/tr,k[0,0]/tr,k[0,1]/tr,k[1,1]/tr,
                     e0,e1,e1-e0,d/(big*tr),tr], dtype=float)


def jack(x):
    n = len(x)
    y = solve(x.mean(axis=0))
    leave = [solve(np.delete(x,i,axis=0).mean(axis=0)) for i in range(n)]
    if y is None or any(a is None for a in leave):
        return y,leave,None
    u = np.array(leave)
    c = u - u.mean(axis=0)
    cov = (n-1)/n * (c.T@c)
    return y,leave,(np.sqrt(cov.diagonal()),(n-1)*(u.mean(axis=0)-y),cov)


def verify_estimate(row, y):
    if row is not None:
        require(y is not None)
        check(row[:6], y[:6])
        check(row[6:], y[ENE], 2e-6)


def level(x, row, ref, b):
    check(row['beta'],BETA[b])
    check(row['restore'],RESTORE[b])
    check([row['G_abs'],row['K_abs']],x.mean(axis=0))
    y,leave,stats = jack(x)
    verify_estimate(row['estimate'],y)
    require(len(row['leave_one'])==GROUPS)
    for z,v in zip(row['leave_one'],leave):
        verify_estimate(z,v)
    complete = row['estimate'] is not None and all(z is not None for z in row['leave_one'])
    require(row['status']==('ok' if complete else 'failed'))
    issues = []
    result = dict(beta=BETA[b], issues=issues, finite_reference=ref)
    if not complete:
        require(all(row[key] is None for key in ('se','bias','covariance')))
        issues.append('MC_SOLVE')
        return result
    check(row['condition'],(1-y[9])/y[9],2e-6)
    # Validate even very small reported errors on the actual solver outputs
    # before comparing to the independent higher-precision pooled roots.
    deletions = np.asarray(row['leave_one'])
    reported_cov = np.cov(deletions.T,ddof=0)*(GROUPS-1)
    check(row['covariance'],reported_cov)
    check(row['se'],np.sqrt(reported_cov.diagonal()))
    check(row['bias'],(deletions.mean(axis=0)-row['estimate'])*(GROUPS-1))
    se,bias,cov = stats
    check(row['se'], se[:9], 2e-6)
    check(row['bias'], bias[:9], 1e-5)
    check(row['covariance'], cov[:9,:9], 5e-6)
    half = [jack(x[i::2]) for i in range(2)]
    u = CRIT*se + abs(bias)
    # Numerical allowance at the level checked independently by the sampler.
    floor = 2e-10*np.maximum(1,abs(ref))
    floor[ENE] = 2e-6*np.maximum(1,abs(ref[ENE]))
    def flag(code, mask):
        issues.extend(code+'_'+COLS[j] for j in np.flatnonzero(mask))
    flag('FINITE_MISMATCH', abs(y-ref)>u+floor)
    flag('LARGE_BIAS',abs(bias)>se+floor)
    rows = [ref,y,*leave]
    if any(h[2] is None for h in half):
        issues.append('HALF_SOLVE')
    else:
        (ya,la,(sa,ba,_)),(yb,lb,(sb,bb,_)) = half
        rows += [ya,yb,*la,*lb]
        lim = HALF_CRIT*np.hypot(sa,sb)+abs(ba)+abs(bb)+2*floor
        flag('HALF_MISMATCH',abs(ya-yb)>lim)
        result.update(half_delta=ya-yb,half_limit=lim)
    worst = min(z[9]/(1-z[9]) for z in rows)
    if worst < 1e-8 or y[9]<=u[9]+floor[9]:
        issues.append('METRIC_RANK')
    result.update(estimate=y,se=se,bias=bias,finite_difference=y-ref,
                  error_allowance=u+floor,min_metric_ratio=worst)
    return result


def reference(ed):
    require(ed['valid'] is True)
    check([ed[k] for k in ('N','h','V0','V1')],[N,H,V0,V1],0)
    check(ed['beta'],BETA,0)
    e = np.asarray(ed['energies'])
    require(e.shape==(2,) and np.isfinite(e).all() and e[0]<=e[1])
    target = np.r_[e,e[1]-e[0]]
    w = np.asarray(ed['weights'])
    require(w.shape==(3,2) and ((w>=0)&(w<=1+1e-9)).all())
    mult = ed['multiplicities']
    require(len(mult)==2 and all(type(n)==int and n>0 for n in [*mult,ed['global_multiplicity_M0']]))
    require(np.isfinite(ed['global_ground']) and ed['global_ground']<=e[0]+1e-8)
    diag = ed['diagnostics']
    residuals = np.array([ed['global_residual'],diag['angular_residual'],diag['eigen_residual'],
                          diag['orthogonality'],*diag['gevp_residual']])
    require(residuals.shape==(7,) and ((0<=residuals)&(residuals<=1e-9)).all())
    ref = []
    for i in range(3):
        m = np.array([ed[k][i] for k in ('G','K')])
        check(m,m.swapaxes(1,2))
        check(m[0].trace(),1)
        mat = np.array([ed[k][i] for k in ('G_absolute','K_absolute')])
        check(mat,m*mat[0].trace())
        z = solve(mat)
        require(z is not None)
        check(z[9],diag['gram_min'][i])
        check(z[6:8],ed['finite'][i],2e-6)
        # The sealed ED values use a direct SVD of the projected columns.
        z[6:8] = ed['finite'][i]
        z[8] = z[7]-z[6]
        ref.append(z)
    return target,w,np.array(ref)


def compare(mc_dir, ed_dir):
    x = raw(mc_dir)
    mc = json.loads((mc_dir/'summary.json').read_text())
    ed = json.loads((ed_dir/'reference.json').read_text())
    require(mc['method']=='even-poisson-v1' and mc['rng']=='PCG64'
            and mc['columns']==COLS[:9] and len(mc['levels'])==3)
    require(0 < mc['kernel_seconds'] <= mc['initialized_seconds'] < math.inf)
    check([mc[k] for k in ('N','h','v0','v1','q','shift','groups','per_group','seed')],
          [N,H,V0,V1,Q,SHIFT,GROUPS,KEEP,SEED],0)
    target,w,ref = reference(ed)
    levels = [level(x[i]*RESTORE[i],mc['levels'][i],ref[i],i) for i in range(3)]
    issues = []
    gap = target[2]
    budget = 0.10*gap
    result = dict(issues=issues,levels=levels,columns=COLS,target=target,
                  weights=w,projection_bias=ref[:,ENE]-target,critical=CRIT,
                  half_critical=HALF_CRIT,budget=budget,global_ground=ed['global_ground'],
                  multiplicities=ed['multiplicities'],global_multiplicity_M0=ed['global_multiplicity_M0'])
    if target[0]-ed['global_ground'] > 1e-8:
        issues.append('SECTOR_ONLY')
    if ed['multiplicities'][0]!=1 or gap<=1e-8:
        issues.append('GROUND_CLUSTER')
    if np.min(w[-1])<0.90:
        issues.append('LOW_OVERLAP')
    if np.max(abs(ref[-1,ENE]-target))>budget:
        issues.append('PROJECTION_BIAS')
    prev,last = levels[-2:]
    if 'estimate' in last:
        # No credit for cancellation of finite-projection and stochastic errors.
        bound = abs(last['finite_difference'][ENE])+last['error_allowance'][ENE]+abs(ref[-1,ENE]-target)
        result.update(total_error_budget_used=bound,delta_to_target=last['estimate'][ENE]-target)
        if np.max(bound)>budget:
            issues.append('ACCURACY')
        if 'estimate' in prev:
            change = (last['estimate']-prev['estimate'])[ENE]
            noise = np.hypot(last['se'],prev['se'])[ENE]
            margin = (last['error_allowance']+prev['error_allowance']-CRIT*(last['se']+prev['se']))[ENE]
            drift = abs(change)+CRIT*noise+margin
            result.update(change=change,change_se=noise,drift_bound=drift)
            if np.max(drift)>budget:
                issues.append('BETA_DRIFT')
    result['passed'] = not issues and not any(row['issues'] for row in levels)
    return result


def test():
    h,v0,v1 = 0.25,1.25,0.75
    off,pp = -1/math.sqrt(math.comb(N,2)),1-4*(N-2)/(N*(N-1))
    k0 = (2*N-3)*v1/2*np.array([[1.,off],[off,pp]])-h*np.diag([N,N-4])
    x0 = np.array([[2*p,p@k0+k0@p] for p in map(np.diag,np.eye(2))])
    audit_draws(x0,np.zeros((2,2),int),np.arange(2),h,v0,v1,32.,32.-N*h)
    # Synthetic nonorthogonal pencil, loss of rank, disjoint group means,
    # delete-one covariance and rejection of an altered estimate.
    v = np.array([[1.,3.],[2.,-1.]])
    m = np.stack([v.T@v,v.T@np.diag([-3.,1.])@v])
    check(solve(m)[ENE],[-3,1,4])
    require(solve(np.ones_like(m)) is None)
    x = np.array([(1+i/16)*m for i in range(GROUPS)])
    y,leaves,stats = jack(x)
    check(stats[0][-1],np.std(x[:,0].trace(axis1=1,axis2=2),ddof=1)/np.sqrt(GROUPS))
    check(stats[0][ENE],[0,0,0])
    g,k = x.mean(axis=0)
    row = dict(beta=BETA[0],restore=RESTORE[0],G_abs=g,K_abs=k,estimate=y[:9],
               se=stats[0][:9],bias=stats[1][:9],covariance=stats[2][:9,:9],
               leave_one=np.asarray(leaves)[:,:9],condition=np.linalg.cond(g),status='ok')
    require(not level(x,row,y,0)['issues'])
    row.update(estimate=None,se=None,bias=None,covariance=None,status='failed')
    require(level(x,row,y,0)['issues']==['MC_SOLVE'])
    try:
        verify_estimate(y[:9]+1,y)
    except ValueError:
        return
    raise ValueError('malformed input accepted')


if __name__ == '__main__':
    if sys.argv[1:]==['test']:
        test()
    else:
        require(len(sys.argv)==5 and sys.argv[1]=='compare')
        mc_path,ed_path,out = map(Path,sys.argv[2:])
        require(not out.exists())
        data = compare(mc_path,ed_path)
        encoded = json.dumps(data,allow_nan=False,default=lambda a:a.tolist())
        with out.open('x', encoding='utf8') as f:
            f.write(encoded+'\n')
