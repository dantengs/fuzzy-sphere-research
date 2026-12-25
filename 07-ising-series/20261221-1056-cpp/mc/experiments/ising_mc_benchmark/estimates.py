"""Block jackknife for four one-dimensional irreducible trial spaces."""
import numpy as np

LABELS = ('L0+', 'L0-', 'L1-', 'L2-')
AXES = [kind+'/'+s for kind in ('energy','gap','phase') for s in LABELS]


def jackknife(center, deleted):
    ok = np.isfinite(center) & np.isfinite(deleted).all(axis=0)
    n = len(deleted)
    bias = np.full(len(center), np.nan)
    cov = np.full((len(center), len(center)), np.nan)
    y = deleted[:,ok]
    if y.size:
        bias[ok] = (n-1)*(y.mean(axis=0)-center[ok])
        cov[np.ix_(ok,ok)] = np.atleast_2d(np.cov(y.T,ddof=0))*(n-1)
    return dict(value=center, bias=bias, cov=cov, se=np.sqrt(cov.diagonal()))


def observables(mean, mass):
    g,k = np.moveaxis(mean.real.diagonal(axis1=-2, axis2=-1), -2, 0)
    with np.errstate(divide='ignore', invalid='ignore'):
        e = np.where(g > 0, k/g, np.nan)
        phase = np.where(mass > 0, g/mass, np.nan)
    return np.concatenate((e,e-e[..., :1],phase),axis=-1)


def analyze(blocks, mass):
    n = len(blocks)
    mean = blocks.mean(axis=0)
    den = mass.mean(axis=0)
    loo = (n*mean-blocks)/(n-1)
    deleted = observables(loo,(n*den-mass)/(n-1))
    result = jackknife(observables(mean,den),deleted)
    sym = (blocks.real + blocks.real.swapaxes(-1,-2))/2
    matrices = sym.mean(axis=0)
    metric = matrices[0].diagonal()
    floor = max(1e-12, 1e-9*metric.max())
    support = (metric>floor) & (loo[:,0].real.diagonal(axis1=1,axis2=2)>floor).all(axis=0)
    matrix_cov = np.cov(sym.reshape(n,-1).T)/n
    raw = blocks.reshape(n,-1)
    result.update(complex_mean=mean, mean_abs=den, matrices=matrices, matrix_cov=matrix_cov,
                  matrix_se=np.sqrt(matrix_cov.diagonal()).reshape(2,4,4),
                  raw_cov=np.cov(np.column_stack([raw.real,raw.imag]).T)/n,
                  imaginary=np.linalg.norm(mean.imag,axis=(1,2)),
                  antihermitian=np.linalg.norm(mean-mean.conj().transpose(0,2,1),axis=(1,2)),
                  support=support, condition=metric.max()/metric.min() if metric.min()>0 else np.inf)
    return result


def difference(a,b):
    return dict(delta=a['value']-b['value'], cov=a['cov']+b['cov'],
                se=np.hypot(a['se'],b['se']))


def issues(result, j, n):
    v, se, bias = (result[k] for k in ('value','se','bias'))
    bad = []
    if not result['support'][j]:
        bad.append('metric support')
    if not v[8+j] >= .1:
        bad.append('phase')
    for name,k in [('energy',j),('gap',4+j)]:
        if k == 4:
            continue
        if not np.isfinite(v[k]) or not 0 < se[k] <= .1:
            bad.append(name+' precision')
        if not abs(bias[k]) <= .5*se[k]:
            bad.append(name+' bias')
    if not (result['matrix_se'] <= np.array([.01,.05*n])[:,None,None]).all():
        bad.append('matrix precision')
    return bad
