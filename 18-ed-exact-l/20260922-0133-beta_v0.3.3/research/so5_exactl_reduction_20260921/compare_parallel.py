import json, tomllib, sys
from pathlib import Path

root=Path(sys.argv[1])
def toml(p):
    with p.open('rb') as f: return tomllib.load(f)
def metrics(p):
    r=json.loads(p.read_text())
    assert r['exitcode']==0, r
    return dict(wall_seconds=r['wall_seconds'],cpu_seconds=r['child_cpu_seconds'],
        average_cores=r['child_cpu_seconds']/r['wall_seconds'],
        utilization=r['cpu_efficiency'],
        simultaneous_peak_RSS_GiB=r['peak_sampled_aggregate_rss_bytes']/2**30)
data={k:metrics(root/k/'resources.json') for k in ['parallel','baseline']}
base=toml(root/'baseline'/'baseline.toml')
data['physics']={}
for name in ['singlet','vector','tensor']:
    a=toml(root/'parallel'/name/'report.toml')
    b=base['targets'][name]
    err=max(abs(x-y) for x,y in zip(a['target_energies'],b['target_energies']))
    assert len(a['target_energies'])==len(b['target_energies'])==6 and err<2e-8
    data['physics'][name]=dict(max_energy_error=err,energies=a['target_energies'],
        reduced_residual_max=max(a['absolute_residuals'][:6]),
        dimension=a['dimension'],solve_seconds=a['solve_seconds'],warm_Hv_seconds=a['warm_Hv_seconds'])
data['wall_speedup']=data['baseline']['wall_seconds']/data['parallel']['wall_seconds']
(root/'comparison.json').write_text(json.dumps(data,indent=2))
print(json.dumps(data,indent=2))
