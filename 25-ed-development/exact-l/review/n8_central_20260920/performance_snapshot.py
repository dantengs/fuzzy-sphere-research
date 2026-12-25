import csv,json,datetime,pathlib
base=pathlib.Path('/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs')
result={'queried_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'running':{},'completed':{}}
for name,path in [('raw240',base/'n8-central-b/raw240/n8_q00_raw240_2578/telemetry/regression/samples.csv'),('atlas',base/'n8-central-c/atlas/n8_q00_atlas_2584/telemetry/regression/samples.csv')]:
    rows=list(csv.DictReader(path.open()))
    rows=[r for r in rows if all(r.get(k) for k in ['elapsed_seconds','aggregate_rss_bytes','live_own_cpu_seconds'])]
    first,last=rows[0],rows[-1]
    def window(seconds):
        end=float(last['elapsed_seconds'])
        start=next((r for r in rows if float(r['elapsed_seconds'])>=end-seconds),first)
        wall=end-float(start['elapsed_seconds'])
        cpu=float(last['live_own_cpu_seconds'])-float(start['live_own_cpu_seconds'])
        return {'wall_seconds':wall,'cpu_seconds':cpu,'average_active_cores':cpu/wall,'fraction_of_8_cores':cpu/wall/8}
    result['running'][name]={'path':str(path),'last_sample_utc':last['timestamp_utc'],'process_counts':sorted(set(int(r['process_count']) for r in rows)), 'whole_run':window(float(last['elapsed_seconds'])),'last_300s':window(300),'last_60s':window(60),'sampled_peak_rss_bytes':max(int(r['aggregate_rss_bytes']) for r in rows),'latest_rss_bytes':int(last['aggregate_rss_bytes']),'affinity_sets':sorted(set(r['root_affinity'] for r in rows))}
for name,path in [('l2_all_66',base/'n8-central-l2b/test_2586/telemetry/resources.json'),('l2_binding',base/'n8-central-l2c/test_2588/telemetry/resources.json'),('q11_helper',base/'n8-central-q11a/test_2587/telemetry/resources.json')]:
    data=json.loads(path.read_text())
    result['completed'][name]={k:data.get(k) for k in ['status','exitcode','wall_seconds','allocated_cores','child_cpu_seconds','cpu_efficiency','peak_sampled_aggregate_rss_bytes','started_utc','finished_utc']}
    result['completed'][name]['path']=str(path)
    result['completed'][name]['average_active_cores']=data['child_cpu_seconds']/data['wall_seconds']
print(json.dumps(result,indent=2))
