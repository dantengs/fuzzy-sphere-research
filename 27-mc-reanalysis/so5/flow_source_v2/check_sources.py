"""Cross-check two independently sealed digitizations after the referee's review.

The only numeric inputs are the two newly extracted tables. No previous
digitization, reference dimensions or expected fixed-point locations enter.
"""
from pathlib import Path
from itertools import combinations
import csv
import hashlib
import json
import math
import sys

root = Path(__file__).resolve().parent
files = [root/'direct/input.csv', root/'evolution/input.csv']
files.extend(Path(p).resolve() for p in sys.argv[1:])

def read(p):
    with p.open(encoding='utf-8-sig') as f:
        rows = list(csv.DictReader(f))
    data = {}
    for row in rows:
        n = float(row['Norb'])
        t, q, s = (float(row[k]) for k in ('theta_over_pi','Q','halfwidth'))
        if not (n.is_integer() and n>0 and math.isfinite(t) and math.isfinite(q)
                and math.isfinite(s) and s>0):
            raise ValueError((p,row))
        data.setdefault(int(n),[]).append((t,q,s))
    if len(rows)!=128 or len(data)!=8:
        raise ValueError('unexpected table size, inspect the source')
    for series in data.values():
        series.sort()
        if len(series)!=16 or len({t for t,_,_ in series})!=16:
            raise ValueError('incomplete or duplicate angle series')
    return data

def compare(left,right):
    source1,source2=left.relative_to(root).as_posix(),right.relative_to(root).as_posix()
    x,y=read(left),read(right)
    if x.keys()!=y.keys():
        raise ValueError('orbital sizes disagree')
    paired = []
    for n in sorted(x):
        for (a,b,c),(d,e,f) in zip(x[n], y[n]):
            paired.append(dict(source1=source1,source2=source2,Norb=n,
                               theta_pi_1=a,theta_pi_2=d,Q1=b,Q2=e,
                               halfwidth1=c,halfwidth2=f,abs_angle_diff=abs(a-d),
                               abs_Q_diff=abs(b-e),abs_halfwidth_diff=abs(c-f),
                               fraction_Q=abs(b-e)/min(c,f),
                               fraction_halfwidth=abs(c-f)/min(c,f)))
    mx={k:max(p[k] for p in paired) for k in
        ['abs_angle_diff','abs_Q_diff','abs_halfwidth_diff','fraction_Q','fraction_halfwidth']}
    return dict(source1=source1,source2=source2,n=len(paired),maxima=mx,
                inspect_source=mx['abs_angle_diff']>1e-4 or
                max(mx['fraction_Q'],mx['fraction_halfwidth'])>.1),paired

if __name__=='__main__':
    summary=[]
    records=[]
    for left,right in combinations(files,2):
        report,rows=compare(left,right)
        summary.append(report)
        records.extend(rows)
    with (root/'source_comparison.csv').open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]))
        w.writeheader()
        w.writerows(records)
    payload=dict(comparisons=summary,
                 files={p.relative_to(root).as_posix():hashlib.sha256(p.read_bytes()).hexdigest()
                        for p in files})
    (root/'source_comparison.json').write_text(json.dumps(payload,indent=2),encoding='utf-8')
    print(json.dumps(summary,indent=2))
