"""Join timestamped STAGE logs to sampled process-tree CPU; no job mutation."""
import bisect,csv,datetime,json,re,sys
from pathlib import Path
root=Path(sys.argv[1]); log=Path(sys.argv[2])
samples=list(csv.DictReader((root/'samples.csv').open()))
times=[datetime.datetime.fromisoformat(r['timestamp_utc']).timestamp() for r in samples]
cpu=[float(r['live_own_cpu_seconds']) for r in samples]
def at(t):
    i=bisect.bisect_right(times,t)
    if i==0 or i==len(times): return None
    if cpu[i]<cpu[i-1]: return None # Process exit can remove live CPU totals.
    return cpu[i-1]+(cpu[i]-cpu[i-1])*(t-times[i-1])/(times[i]-times[i-1])
starts={}; result=[]
pattern=re.compile(r'STAGE_(BEGIN|END) context=(\S+) name=(\S+) epoch=([\d.eE+\-]+)')
for line in log.read_text(errors='replace').splitlines():
    m=pattern.search(line)
    if not m: continue
    kind,ctx,name,epoch=m.groups();t=float(epoch);key=(ctx,name)
    if kind=='BEGIN': starts[key]=t;continue
    if key not in starts:continue
    begin=starts.pop(key);a,b=at(begin),at(t);wall=t-begin
    cost=None if a is None or b is None else b-a
    result.append(dict(context=ctx,phase=name,wall_seconds=wall,
        sampled_cpu_seconds=cost,average_cores=None if cost is None else cost/wall,
        utilization_32cores=None if cost is None else cost/wall/32,
        caution='1-second sample interpolation; short phases are approximate, not exact CPU accounting'))
(root/'phase_cpu.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps(result,indent=2))
