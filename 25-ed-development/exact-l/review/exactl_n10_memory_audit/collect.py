import pathlib,subprocess,json,hashlib
out=pathlib.Path(__file__).resolve().parent
files=['experiments/dqcp_sector_pipeline.jl','experiments/raw_helpers.jl','experiments/raw_coordinates.jl','experiments/dqcp_initial_budget.toml','models/SO5DQCP/src/action.jl','models/SO5DQCP/src/blocks.jl','models/SO5DQCP/src/tower.jl','models/SO5DQCP/src/observables.jl','models/SO5DQCP/src/tensors.jl','packages/FuzzySphereCore/src/solvers.jl','packages/FuzzySphereCore/src/operators.jl']
remote='/nfs/work/researcher/alpha_0.1.0_memory/alpha020_forecast_fresh_20260921'
script='import pathlib,json\nr=pathlib.Path('+repr(remote)+')\nfiles='+repr(files)+'\nprint(json.dumps({"source":{p:(r/"code"/p).read_text() for p in files},"summary":(r/"results/n10/summary.toml").read_text(),"complete":(r/"results/n10/ANALYSIS_COMPLETE").read_text(),"submission":(r/"results/n10/submission.json").read_text()}))'
data=json.loads(subprocess.run(['ssh','cluster-example','python3','-'],input=script.encode(),capture_output=True,check=True).stdout)
records=[]
repo=out.parents[1]/'alpha_0.2.0_forecast_fresh'
for p,s in data.pop('source').items():
 dest=out/'source'/p;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(s.encode())
 commits={}
 for c in ['f8989f08c1c1cec4cee21716bfe2d090c53e6308','1511a1d547da07c63ada6e744b3401c8ddc6117d']:
  v=subprocess.run(['git','-C',str(repo),'show',c+':'+p],capture_output=True)
  commits[c]=v.returncode==0 and v.stdout.decode().replace('\r\n','\n')==s.replace('\r\n','\n')
 records.append({'path':p,'sha256':hashlib.sha256(s.encode()).hexdigest(),'matches_git_normalized':commits})
(out/'live_evidence.json').write_text(json.dumps({'remote':remote,'source':records,**data},ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(records,indent=2))
