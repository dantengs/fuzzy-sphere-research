"""Accounting after unblinding. Pure regrouping of existing receipts."""
import json,csv,sys
from datetime import datetime
from pathlib import Path
from collections import defaultdict
from paths import read,save
out=Path(sys.argv[1])
def stage(name,multi=False):
    slot=defaultdict(int); values=[]
    dirs=[name+str(i) for i in range(5)] if multi else [name]
    for folder in dirs:
        prefix=Path(folder)
        values.append(read(prefix/'timing.time.json'))
        with (prefix/'timing.rss.csv').open() as f:
            for row in csv.DictReader(f):
                slot[row['slot_ns']]+=int(row['rss_kib'])
    start=min(datetime.fromisoformat(x['start_utc']) for x in values)
    end=max(datetime.fromisoformat(x['stop_utc']) for x in values)
    return dict(wall_s=max(z['wall_s'] for z in values),span_s=(end-start).total_seconds(),
       cpu_s=sum(z['cpu_user_s']+z['cpu_sys_s'] for z in values),single_MiB=max(z['rss_kib'] for z in values)/1024,
       sampled_MiB=max(slot.values())/1024,jobs=[z['job'] for z in values])
s={k:stage(k,k in ('run','paths','swap')) for k in ['fit1','sample1','run','paths','swap','lock1','reviewA','reviewB','reviewR','reveal1']}
def combine(names):
    return dict(stages=names,**{k:f(s[n][k] for n in names) for k,f in
        [('wall_s',sum),('span_s',sum),('cpu_s',sum),('single_MiB',max),('sampled_MiB',max)]})
routes=dict(A=combine(['sample1','run','reviewA']),B=combine(['fit1','sample1','run','paths','reviewB']),
           AR=combine(['sample1','run','paths','swap','reviewR']),BR=combine(['fit1','sample1','run','paths','swap','reviewR']),
           common_blind=combine(['fit1','sample1','run','paths','swap','lock1']))
workers=read('lock1/resources.json')['workers']
report=dict(stages=s,routes=routes,solver_peak_MiB=max(z['max_rss_kib'] for z in workers)/1024,
         solver_cpu_s=sum(z['user_s']+z['sys_s'] for z in workers))
pair=read('lock1/predictions.json')['methods']
for key in ['A','B','AR','BR']:
    d=pair[key];x=routes[key]
    x['estimated_relative_cost']=d['mc']['gap_se']**2*x['cpu_s']/(pair['A']['mc']['gap_se']**2*routes['A']['cpu_s'])
save(out/'costs.json',report)
with (out/'time.csv').open('x',newline='') as f:
    fields=['method','wall_s','cpu_s','single_MiB','sampled_MiB','stages']
    w=csv.DictWriter(f,fields,extrasaction='ignore');w.writeheader()
    for k,v in routes.items(): w.writerow(dict(v,method=k,stages='+'.join(v['stages'])))
    fp=Path('fuzz_time/43373')
    cold=read(fp/'cold.time.json');warm=read(fp/'warm.time.json')
    t=float(next(x.split('=')[1] for x in (fp/'warm.metrics').read_text().splitlines() if x.startswith('pipeline_s=')))
    w.writerow(dict(method='FuzzifiED cold',wall_s=cold['wall_s'],cpu_s=cold['user_s']+cold['sys_s'],single_MiB=cold['rss_kib']/1024))
    w.writerow(dict(method='FuzzifiED hot',wall_s=t,sampled_MiB=warm['hot_sample_max_rss_kib']/1024))
