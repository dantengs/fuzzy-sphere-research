import csv,json,datetime as dt
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parent
with (root/'samples.tsv').open(newline='') as f:
    raw=list(csv.DictReader(f,delimiter='\t'))
rs=[r for r in raw if r['available']=='True' and r['sampled_cumulative_cpu_seconds_lower_bound']!='NA']
x=np.array([dt.datetime.fromisoformat(r['timestamp']).timestamp() for r in rs]);y=np.array([float(r['sampled_cumulative_cpu_seconds_lower_bound']) for r in rs]);rss=np.array([int(r['rss_bytes']) for r in rs])
def event(s):return dt.datetime.fromisoformat('2026-10-10T'+s+'+00:00').timestamp()
events=[('准备+L0复用','11:00:22','11:08:23.915'),('L1原态复验','11:08:23.915','11:09:00.210'),('L1 k48尝试','11:09:00.210','11:14:51.547'),('L1 k72扩窗','11:14:51.547','11:25:03.522'),('L1独立复算+写入','11:25:03.522','11:36:11.619'),('L2原态复验','11:36:11.619','11:37:32.337')]
phases=[]
for name,a,b in events:
    a,b=event(a),event(b);wall=b-a;cpu=float(np.interp(b,x,y)-np.interp(a,x,y));sel=(x>=a)&(x<=b)
    phases.append(dict(name=name,wall_seconds=wall,average_busy_cores=cpu/wall,percent_of_256=100*cpu/wall/256,peak_sampled_RSS_GiB=float(max(rss[sel])/2**30) if sel.any() else None))
phases.append(dict(name='L2扩窗进行中',wall_seconds=x[-1]-event('11:37:32.337'),average_busy_cores=float((y[-1]-np.interp(event('11:37:32.337'),x,y))/(x[-1]-event('11:37:32.337')))))
latest=json.loads((root/'latest.json').read_text());slurm=[]
with (root/'slurm_snapshots.tsv').open(newline='') as f:
    for r in csv.DictReader(f,delimiter='\t'):
        if r['available']=='True':
            bits=r['stdout'].strip().split('|')
            if len(bits)>=3 and bits[2].endswith('K'):slurm.append(float(bits[2][:-1])*1024)
recent=[]
for seconds in (60,300,600):
    start=max(x[0],x[-1]-seconds);busy=float((y[-1]-np.interp(start,x,y))/(x[-1]-start));recent.append(dict(window_seconds=seconds,average_busy_cores=busy,percent_of_256=100*busy/256))
result=dict(sample_timestamp_UTC=latest['timestamp'],elapsed_seconds=latest['elapsed_seconds'],average_busy_cores_lower_bound=latest['average_busy_cores_lower_bound'],percent_of_256_lower_bound=latest['percent_of_allocated_physical_cores_lower_bound'],aggregate_RSS_peak_GiB=latest['proc']['peak_sampled_aggregate_rss_bytes']/2**30,slurm_MaxRSS_peak_GiB=max(slurm)/2**30,phase_estimates=phases,recent_windows=recent,limits='Substage times are inferred from completion-file timestamps; they include computation, validation, serialization and hash. Live sampled CPU is a lower bound, not final wait4 accounting.')
(root/'analysis.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8');print(json.dumps(result,ensure_ascii=False,indent=2))
