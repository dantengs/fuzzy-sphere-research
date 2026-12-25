from pathlib import Path
import json,csv
from datetime import datetime
ROOT=Path(__file__).resolve().parent
def load(p): return json.loads(p.read_text(encoding='utf-8-sig'))
def dt(s): return datetime.fromisoformat(s.replace('Z','+00:00'))
def meta(p): return dict(line.split('=',1) for line in p.read_text().splitlines() if '=' in line)
def seconds(s):
    days,clock=s.split('-') if '-' in s else ('0',s)
    a=[float(x) for x in clock.split(':')]
    return int(days)*86400+sum(x*60**i for i,x in enumerate(reversed(a)))
records=[]; starts=[];ends=[]
for j in load(ROOT/'new/monitor.json'):
    r=load(ROOT/'new'/j['name'].split('/')[1]/'resources.json')
    starts.append(dt(r['started_utc']));ends.append(dt(r['finished_utc']))
    records.append(dict(version='new',job=j['id'],task=j['name'],node=j['node'],wall_minutes=r['wall_seconds']/60,
       average_busy_cores=r['child_cpu_seconds']/r['wall_seconds'],allocated_utilization_percent=r['cpu_efficiency']*100,
       allocated_physical_cores=r['allocated_cores'],cpu_seconds=r['child_cpu_seconds'],
       sampled_peak_GB=r['peak_sampled_aggregate_rss_bytes']/1e9,
       child_highwater_GB=r['children_rusage_after']['maxrss_raw']*1024/1e9,
       evidence='exit rusage CPU; 1s aggregate RSS; largest child highwater separately'))
for folder in sorted((ROOT/'old/resources').iterdir()):
    m=meta(folder/'launch.meta');e=meta(folder/'exit.meta')
    wall=(dt(e['finished_utc'])-dt(e['started_utc'])).total_seconds()
    cpus={};rss=0
    for line in (folder/'sstat_live.log').read_text().splitlines():
        a=line.split('|')
        if len(a)!=6 or not a[0].startswith(m['job_id']+'.'): continue
        cpu=seconds(a[2])*int(a[1]);cpus[a[0]]=max(cpus.get(a[0],0),cpu)
        v=a[3];mult={'K':1024,'M':1024**2,'G':1024**3}
        if v: rss=max(rss,float(v[:-1])*mult[v[-1]] if v[-1] in mult else float(v))
    cpu=sum(cpus.values());cores=int(m['allocated_physical_cores'])
    records.append(dict(version='old',job=m['job_id'],task=folder.name,node=m['node'],wall_minutes=wall/60,
       average_busy_cores=cpu/wall,allocated_utilization_percent=cpu/wall/cores*100,allocated_physical_cores=cores,
       cpu_seconds=cpu,sampled_peak_GB=rss/1e9,child_highwater_GB='',evidence='30s sstat maxima per step; CPU estimate/lower bound; job includes validation'))
with (ROOT/'resource_comparison.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
new=[r for r in records if r['version']=='new']
tot=dict(new_elapsed_hours=(max(ends)-min(starts)).total_seconds()/3600,new_start=min(starts).isoformat(),new_finish=max(ends).isoformat(),
    new_summed_node_hours=sum(r['wall_minutes'] for r in new)/60,new_busy_core_hours=sum(r['cpu_seconds'] for r in new)/3600,
    new_allocated_utilization_percent=100*sum(r['cpu_seconds'] for r in new)/sum(r['wall_minutes']*60*r['allocated_physical_cores'] for r in new),
    new_max_sampled_peak_GB=max(r['sampled_peak_GB'] for r in new),new_max_child_highwater_GB=max(r['child_highwater_GB'] for r in new))
(ROOT/'resource_totals.json').write_text(json.dumps(tot,indent=2),encoding='utf-8')
print(json.dumps(tot,indent=2))
for r in records: print(r['version'],r['job'],round(r['wall_minutes'],2),round(r['average_busy_cores'],2),round(r['allocated_utilization_percent'],2),round(r['sampled_peak_GB'],3),r['child_highwater_GB'])
