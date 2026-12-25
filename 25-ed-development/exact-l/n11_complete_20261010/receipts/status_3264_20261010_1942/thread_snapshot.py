"""Read-only, three-second sampling of the existing Julia process."""
import json,os,time
from pathlib import Path
PID=648499
ticks=os.sysconf('SC_CLK_TCK')
def stat(path):
    data=Path(path).read_text();v=data[data.rfind(')')+2:].split()
    return {'cpu':(int(v[11])+int(v[12]))/ticks,'state':v[0],'minor':int(v[7]),'major':int(v[9])}
def threads():
    result={}
    for p in Path(f'/proc/{PID}/task').iterdir():
        try:result[int(p.name)]=stat(p/'stat')
        except (FileNotFoundError,ProcessLookupError):pass
    return result
def io():
    return {a:int(b) for a,b in (line.split(':') for line in Path(f'/proc/{PID}/io').read_text().splitlines())}
a=threads();ia=io();pa=stat(f'/proc/{PID}/stat');t=time.monotonic();time.sleep(3);b=threads();ib=io();pb=stat(f'/proc/{PID}/stat');wall=time.monotonic()-t
cpu=sorted(((k,(v['cpu']-a[k]['cpu'])/wall,v['state']) for k,v in b.items() if k in a),key=lambda x:-x[1])
status={a:b.strip() for a,b in (s.split(':',1) for s in Path(f'/proc/{PID}/status').read_text().splitlines() if ':' in s)}
print(json.dumps({'pid':PID,'sample_seconds':wall,'busy_cores':(pb['cpu']-pa['cpu'])/wall,'threads_total':len(b),'threads_above_10_percent_cpu':sum(x[1]>.1 for x in cpu),'thread_state_counts':{s:sum(v['state']==s for v in b.values()) for s in ('R','S','D')},'top_threads':cpu[:10],'process_swap':status.get('VmSwap'),'process_RSS':status.get('VmRSS'),'process_HWM':status.get('VmHWM'),'major_faults_delta':pb['major']-pa['major'],'read_chars_delta':ib['rchar']-ia['rchar'],'read_bytes_delta':ib['read_bytes']-ia['read_bytes'],'write_bytes_delta':ib['write_bytes']-ia['write_bytes']},indent=2))
