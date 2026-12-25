"""Post-release diagnostic only. ROOT on epyc9755."""
import json
import math
import sys
from pathlib import Path
from statistics import fmean, stdev
import numpy as np

channels = ('log_modulus', 'phase', 'linearized_energy')
lags = (1, 2, 4, 8, 16, 32, 64)
windows = dict(main=(0,512,32), short=(0,512,16),
               first=(0,256,32), last=(256,512,32))
issues, differences = {}, {}


def audit(path, expected, actual):
    if isinstance(expected, dict) and isinstance(actual, dict):
        for k, v in expected.items():
            audit(path+'.'+k, v, actual.get(k, 'MISSING'))
    elif isinstance(expected, list) and isinstance(actual, list) and len(expected)==len(actual):
        for i, v in enumerate(expected):
            audit(path+'.'+str(i), v, actual[i])
    elif expected != actual or isinstance(expected,bool) != isinstance(actual,bool):
        if type(expected) in (int,float) and type(actual) in (int,float):
            differences[path] = actual - expected
        else:
            differences[path] = [expected, actual]


def records(path):
    rows = []
    for t, line in enumerate(path.read_text().splitlines(), -64):
        r = json.loads(line)
        if (not isinstance(r,list) or len(r)!=(2 if t<0 else 7)
                or type(r[0])!=int or r[0]!=t
                or not all(type(x) in (int,float) and math.isfinite(x) for x in r)
                or not 0<=r[1]<=1):
            raise ValueError('bad record at sweep '+str(t))
        if t>=0:
            rows.append(r[1:])
    if len(rows)!=512:
        raise ValueError('wrong retained count '+str(len(rows)))
    return np.array(rows,dtype=float).T.tolist()


def acf(x):
    n = len(x)
    m = fmean(x)
    y = [v-m for v in x]
    def cov(k):
        return math.fsum(a*b for a,b in zip(y,y[k:]))
    d = cov(0)
    if not d or min(x)==max(x):
        return dict(value=0., reason='constant_series')
    rho = [cov(k)/d for k in range(n//4)]
    out = dict(value=0., reason='positive_pairs_reach_cutoff',
               rho={k:rho[k] for k in lags if k<len(rho)}, positive_pairs=n//8)
    for k in range(0,len(rho),2):
        pair = rho[k]+rho[k+1]
        if pair<=0:
            g = max(1.,2*math.fsum(rho[:k])-1)
            out.update(value=n/g, reason=None, first_nonpositive_pair=k//2,
                       positive_pairs=k//2, stop_sum=pair, g=g)
            break
    return out


def jack(t, deleted):
    b = len(deleted)
    m = fmean(deleted)
    return dict(value=t, se=math.sqrt((b-1)/b*math.fsum((v-m)**2 for v in deleted)),
                bias=(b-1)*(m-t), max_delete=max(abs(v-t) for v in deleted))


def deletions(z,n,b):
    for i in range(0,len(z),b):
        yield fmean(z[:i]+z[i+b:]), fmean(n[:i]+n[i+b:])


def influence(z,n,e,b):
    pairs = list(deletions(z,n,b))
    if min(p for p,_ in pairs)<=0:
        return dict(unavailable='nonpositive deleted phase')
    shifts = [u/p-e for p,u in pairs]
    i = max(range(len(shifts)), key=lambda j:abs(shifts[j]))
    center = fmean(shifts)
    squares = [(v-center)**2 for v in shifts]
    total = math.fsum(squares)
    return dict(start=i*b, signed_shift=shifts[i],
                largest_variance_share=max(squares)/total if total else 'zero spread',
                share_start=squares.index(max(squares))*b if total else 'zero spread')


def contrast(d,s,u=0.):
    return dict(delta=d,se=s,allowance=u,limit=4*s+u,passed=abs(d)<=4*s+u)


def trial(label, data, summary):
    a,z,iz,n,im,log = data
    w, checks, extra = {}, {}, {}
    acc = fmean(a)
    checks['acceptance'] = .05<=acc<=.995
    out = dict(acceptance=acc, windows=w, checks=checks, halves={}, imaginary={})
    for key,(lo,hi,b) in windows.items():
        p,u = z[lo:hi],n[lo:hi]
        dz,dn = zip(*deletions(p,u,b))
        phase = fmean(p)
        stats = [acf(log[lo:hi]),acf(p)]
        if phase>0:
            e = fmean(u)/phase
            stats.append(acf([x-e*y for x,y in zip(u,p)]))
        else:
            stats.append(dict(reason='nonpositive full phase'))
        if key=='main':
            out['ess'] = dict(zip(channels,stats))
            for name,s in out['ess'].items():
                checks['ess_'+name] = s.get('value',0)>=64
        if min(phase,min(dz))<=0:
            issues[label+'.'+key] = 'nonpositive full or deleted phase'
            w[key] = None
            continue
        energy = jack(e,[x/y for x,y in zip(dn,dz)])
        ph = jack(phase,dz)
        w[key] = dict(block=b,blocks=len(dz),phase=ph,energy=energy,
                      min_delete_denominator=min(dz))
        checks[key+'_positive_energy_se'] = energy['se']>0
        flat = dict(phase=phase,phase_se=ph['se'],energy=e,se=energy['se'],
                    bias=energy['bias'],max_delete=energy['max_delete'],
                    ess=[s['value'] for s in stats])
        audit('summary.'+label+'.'+key,flat,summary.get(key,{}))
    for name,x in [('phase',iz),('numerator',im)]:
        means = [fmean(x[i:i+32]) for i in range(0,512,32)]
        test = contrast(fmean(x),stdev(means)/4)
        out['imaginary'][name] = test
        checks['imaginary_'+name] = test['passed']
    if w['first'] and w['last']:
        for name in ('energy','phase'):
            x,y = (w[k][name] for k in ('first','last'))
            test = contrast(x['value']-y['value'],math.hypot(x['se'],y['se']))
            out['halves'][name] = test
            checks['halves_'+name] = test['passed']
    else:
        issues[label+'.halves'] = 'invalid half window'
    if w['main']:
        t,p = w['main']['energy'],w['main']['phase']
        s = t['se']
        checks.update(phase_significance=p['value']>5*p['se'],
                      bias=abs(t['bias'])<=s/2,maximum_deletion=t['max_delete']<=2*s)
        extra = dict(sample=influence(z,n,t['value'],1),
                     block=influence(z,n,t['value'],32))
        if w['short'] and w['short']['energy']['se']:
            r = s/w['short']['energy']['se']
            out['se_ratio'] = r
            checks['se_ratio'] = .5<=r<=2
        else:
            issues[label+'.se_ratio'] = 'short SE zero or unavailable'
    else:
        issues[label+'.main_checks_and_influence'] = 'invalid main window'
    out['passed'] = all(w.values()) and 'se_ratio' in out and all(checks.values())
    return out,extra


def main(folder,comparison,dest):
    if sys.version_info[:3]!=(3,9,25) or np.__version__!='2.0.2':
        raise SystemExit('Requires Python 3.9.25 and NumPy 2.0.2')
    def read(path):
        try:
            doc = json.loads(path.read_text())
            if not isinstance(doc,dict):
                raise ValueError('expected object')
            return doc
        except (OSError,ValueError) as exc:
            issues[path.name] = str(exc)
            return {}
    summary,comp = read(folder/'summary.json'),read(comparison)
    if summary.get('stage','pilot')!='pilot' or comp.get('through','pilot')!='pilot':
        raise SystemExit('pilot only')
    audit('summary',dict(stage='pilot',warm=64,beta=.5,dt=.025,keep=512,
                         numpy='2.0.2',scipy='1.13.1'),summary)
    audit('comparison',dict(through='pilot',mc_pin='38209b06258dd66a9fd498a7298ffaf11b2af478'),comp)
    pilot = comp.get('stages',{}).get('pilot',{})
    report = dict(scope='pilot diagnosis only',lags=lags,unavailable=issues,
                  comparison_errors=pilot.get('errors',[]),trials={},mc={},
                  audit_actual_minus_own_or_expected_actual=differences)
    mc = report['mc']
    for name in ('even','odd'):
        try:
            data = records(folder/(name+'.jsonl'))
            t,extra = trial(name,data,summary.get(name) or {})
        except (OSError,ValueError,ArithmeticError,TypeError) as exc:
            issues[name] = str(exc)
            continue
        ref = pilot.get('trials',{}).get(name,{})
        base = dict(t,ess={k:{f:v for f,v in s.items() if f in
                    ('value','reason','first_nonpositive_pair')} for k,s in t['ess'].items()})
        audit('comparison.'+name,base,ref)
        report['trials'][name] = dict(t,influence=extra,comparison_errors=ref.get('errors',[]))
        if t['windows']['main']:
            e = t['windows']['main']['energy']
            mc[name] = dict(value=e['value'],se=e['se'])
    if len(mc)==2:
        a,b = mc['even'],mc['odd']
        gap,s = b['value']-a['value'],math.hypot(a['se'],b['se'])
        mc['gap'] = dict(value=gap,se=s)
        audit('summary',dict(gap=gap,gap_se=s),summary)
        report['odd_gap_variance_fraction'] = (b['se']/s)**2 if s else 'zero gap SE'
    else:
        issues['gap'] = 'requires both main estimates'
    for q,m in mc.items():
        row = pilot.get('rows',{}).get(q,{})
        expected = dict(mc=m,beta=.5,dt=.025,discard=64,keep=512,stage='pilot',observable=q)
        ed = row.get('finite_ed') or {}
        if all(type(ed.get(k)) in (float,int) for k in ('value','uncertainty')) and ed['uncertainty']>=0:
            expected['finite_comparison'] = contrast(m['value']-ed['value'],m['se'],ed['uncertainty'])
        else:
            issues[q+'.finite_comparison'] = 'missing or invalid comparison ED fields'
        audit('rows.'+q,expected,row)
    payload = json.dumps(report,indent=2,allow_nan=False)
    with dest.open('x',encoding='utf-8') as f:
        f.write(payload+'\n')


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
