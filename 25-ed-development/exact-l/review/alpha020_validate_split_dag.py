from pathlib import Path
import subprocess,os,json
root=Path(__file__).resolve().parent.parent/'alpha_0.2.0';out=root/'results/parallel_split_dag_n4';out.mkdir(exist_ok=False)
env=os.environ.copy();env['JULIA_DEPOT_PATH']=str(root.parent/'.julia-depot');env['DQCP_SECTOR_DAG']='1'
julia='X:/research/O5 vector model fuzzy sphere/.runtime/julia-1.11.7/bin/julia.exe'
cmd=[julia,'--startup-file=no','--project='+str(root),'--threads=2',str(root/'experiments/dqcp_sector_pipeline.jl'),'4']
def start(stage):
    f=(out/(stage+'.log')).open('w',encoding='utf-8')
    return subprocess.Popen(cmd+[stage,str(out),'-0.7'],env=env,cwd=root,stdout=f,stderr=subprocess.STDOUT,creationflags=subprocess.CREATE_NO_WINDOW),f
p,f=start('basis');assert p.wait()==0;f.close()
ps=[(s,*start(s)) for s in ('scalar_initial','stress_initial','descendant_initial','vector_initial')]
for s,p,f in ps:
    code=p.wait();f.close();print(s,code,flush=True);assert code==0
ps=[(s,*start(s)) for s in ('scalar_window','stress_window','descendant_window','vector_window')]
for s,p,f in ps:
    code=p.wait();f.close();print(s,code,flush=True);assert code==0
p,f=start('analysis');code=p.wait();f.close();print('analysis',code,flush=True);assert code==0
subprocess.run([julia,'--startup-file=no','--project='+str(root),str(root/'experiments/memory_compare_final.jl'),str(root/'results/parallel_batch4_pipeline_n4'),str(out),str(out/'comparison.toml')],check=True,env=env,cwd=root)
