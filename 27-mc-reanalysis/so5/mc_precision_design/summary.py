from pathlib import Path
import csv,json
from collections import defaultdict
root=Path(__file__).resolve().parent
def read(s):
    with (root/s).open(encoding='utf8') as f:return list(csv.DictReader(f))
def key(r):return (r['plan'],r['angles'],float(r['se']))
def model(r):return (int(r['group']),r['truth'])
summ=[]
base={(*key(r),*model(r)):float(r['profiled']) for r in read('sensitivity.csv')}
for pref in ['stress','extra']:
    items=read(pref+'_sensitivity.csv')
    print(pref,'models',len(items),'unconverged winners',sum(int(r['status'])<1 for r in items),
       'trials',sum(int(r['starts']) for r in items),'misses',sum(int(r['failed_starts']) for r in items),
       'out of range',sum(int(r['below_0_or_above_1']) for r in items))
    if pref=='stress':
        print('max profile change',max(abs(float(r['profiled'])-base[(*key(r),*model(r))]) for r in items))
    sets=defaultdict(dict)
    for r in items:
        sets[key(r)][model(r)]=float(r['gain'])
    for (plan,theta,se),v in sets.items():
        assert len(v)==10
        row=dict(scenario=pref,plan=plan,angle_set=theta,sigma=se,smallest=min(v.values()),largest=max(v.values()))
        row.update({str(g)+'_'+side:x for (g,side),x in v.items()})
        summ.append(row)
        print(plan,theta,se,round(row['smallest'],3),round(row['largest'],3))
with (root/'design_summary.csv').open('w',encoding='utf8',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=list(summ[0]))
    writer.writeheader()
    writer.writerows(summ)

