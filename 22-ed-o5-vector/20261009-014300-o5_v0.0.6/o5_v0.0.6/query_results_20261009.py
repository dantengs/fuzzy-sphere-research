"""Read-only compact extraction; no state-vector loads or job mutations."""
import datetime as dt
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import tomllib

sys.dont_write_bytecode = True
root = Path(sys.argv[1])
out = {}
for run in ('results_n4_retry1', 'results_n10'):
    folder = root / run
    control = json.loads((folder / 'controller.json').read_text())
    result = {k: control.get(k) for k in ('status','active_phase','error','started_unix','finished_unix','affinity')}
    result['affinity'] = {k: (result['affinity'] or {}).get(k) for k in ('host','allocated_physical_cores','slurm_job_id')}
    for k in ('started_unix','finished_unix'):
        if result[k]: result[k + '_shanghai'] = dt.datetime.fromtimestamp(result[k],dt.timezone(dt.timedelta(hours=8))).isoformat()
    result['accepted_phases'] = len(control.get('phases',[]))
    if (folder/'summary.json').exists():
        summary = json.loads((folder/'summary.json').read_text())
        result['summary'] = {k:summary.get(k) for k in ('status','accepted_blocks','accepted_transitions','raw_ope')}
    result['blocks'] = []
    for block in sorted((folder/'blocks').glob('*')):
        item = {'id':block.name}
        for phase in ('solve','label'):
            path=block/(phase+'.toml')
            if not path.exists(): continue
            data=tomllib.loads(path.read_text())
            small={k:data.get(k) for k in ('status','active_stage','dimension','closed_window_states','matvec_calls','orthogonality_error')}
            small['receipt_sha_ok']=hashlib.sha256(path.read_bytes()).hexdigest()==Path(str(path)+'.sha256').read_text().strip()
            for key in ('H_residuals','H_residuals_after_rotation','C2_residuals'):
                if data.get(key): small[key+'_max']=max(data[key])
            if phase=='label':
                small['energies']=data.get('energies');small['C2']=data.get('C2')
            small['stages']={k:{q:v.get(q) for q in ('seconds','cpu_seconds','peak_rss_bytes')} for k,v in data.get('stages',{}).items()}
            if (block/(phase+'.controller.json')).exists():
                acceptance=json.loads((block/(phase+'.controller.json')).read_text())
                small['accepted']=acceptance.get('accepted');small['controller_status']=acceptance.get('status')
            item[phase]=small
        result['blocks'].append(item)
    resources=[]
    for path in sorted(folder.rglob('*.resources.json')):
        data=json.loads(path.read_text())
        resources.append({'phase':str(path.relative_to(folder)),**{k:data.get(k) for k in ('status','wall_seconds','cpu_seconds','average_busy_cores','allocated_core_utilization_percent','wait4_peak_rss_bytes','exit_code')}})
    result['resources']=resources
    totalwall=sum(r['wall_seconds'] for r in resources)
    totalcpu=sum(r.get('cpu_seconds') or 0 for r in resources)
    cores=result['affinity']['allocated_physical_cores']
    result['aggregate']={'wall_seconds_children':totalwall,'cpu_seconds_children':totalcpu,
        'average_busy_cores':totalcpu/totalwall,'allocated_core_utilization_percent':100*totalcpu/totalwall/cores,
        'peak_rss_gib':max(r.get('wait4_peak_rss_bytes') or 0 for r in resources)/1024**3}
    if run=='results_n10':
        result['ope']={}
        for path in sorted((folder/'ope').glob('*.toml')):
            data=tomllib.loads(path.read_text())
            result['ope'][path.stem]={k:v for k,v in data.items() if k not in ('stages','forward_assembly','reverse_assembly','source_sha256','baseline_memory','final_memory','coupling','config')}
        a=folder/'ope/neutral_phi.toml';b=folder/'ope/phi_tensor.toml'
        if a.exists() and b.exists():
            spec=importlib.util.spec_from_file_location('controller',root/'code/o5_v0.0.6/serial_controller.py')
            mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
            result['combined_raw_ope']=mod.combine_raw_ope(tomllib.loads(a.read_text()),tomllib.loads(b.read_text()))
    out[run]=result
print(json.dumps(out,indent=2))
