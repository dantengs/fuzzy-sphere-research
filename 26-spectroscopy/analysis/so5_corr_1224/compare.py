"""Pairwise crossings on the common grid. No g* constraint."""
from ground import D,save
import csv,itertools
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
with (D/'ED.csv').open() as f: ds=list(csv.DictReader(f))
ns=range(5,13)
vals={n:{float(x['g']):x for x in ds if int(x['N'])==n} for n in ns}
grid=sorted(set.intersection(*(set(vals[n]) for n in ns)))
assert len(grid)==24
tags=[0.35726224566965104,0.3376624675016477,0.32009617671022367,0.3046935751923473,0.2911916292034067,0.27928058682025575,0.26867736696100397,0.2591569170748784]
tests=[]
for n,check in zip(ns,tags):
    p,=[r for r in vals[n].values() if r['is_gstar'].lower()=='true']
    tests.append(dict(N=n,g=p['g'],old_fullQ_S1=check,new_S1=p['S1'],error=abs(check-float(p['S1']))))
assert max(x['error'] for x in tests)<1e-10
save('checks.csv',tests)
print('max S1 error',max(x['error'] for x in tests))
print('shared',grid)
rows=[]
for k in ['R','R_no_form']:
    for n,m in itertools.combinations(ns,2):
        y=[float(vals[n][g][k])-float(vals[m][g][k]) for g in grid]
        f=PchipInterpolator(grid,y)
        count=0
        for a,b,c,d in zip(grid,grid[1:],y,y[1:]):
            if c*d>=0:continue
            count+=1
            lin=a-c*(b-a)/(d-c)
            rows.append(dict(field=k,N=n,M=m,lo=a,hi=b,linear=lin,pchip=brentq(f,a,b)))
        if count==0:rows.append(dict(field=k,N=n,M=m,lo='',hi='',linear='',pchip=''))
save('crossings.csv',rows)
for k in ['R','R_no_form']:
    print(k,[(x['N'],x['M'],round(x['linear'],5) if x['linear'] else None,round(x['pchip'],5) if x['pchip'] else None) for x in rows if x['M']-x['N'] in (1,2) and x['field']==k])
for g in grid: print(g,*[round(float(vals[n][g]['R']),6) for n in ns])
