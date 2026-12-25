"""Prepare two immutable benchmark snapshots by incremental, non-deleting overlay."""
from pathlib import Path
import hashlib
import io
import json
import shlex
import subprocess
import sys
import tarfile

workspace=Path(__file__).resolve().parent.parent
repo=workspace/'alpha_0.1.0'
git=['git','-c',f'safe.directory={repo.as_posix()}','-C',str(repo)]
base='/nfs/work/researcher/alpha_0.1.0_memory'
dest=base+'/final_20260921'
q=shlex.quote
def run(args):
    return subprocess.check_output(args,text=True,encoding='utf-8').strip()
def source(ref,path):
    return subprocess.check_output([*git,'show',f'{ref}:{path}'])
def files(ref):
    listed=run([*git,'ls-tree','-r','--name-only',ref,'--','packages','models']).splitlines()
    return [p for p in listed if p.endswith('.jl')]+[
        'experiments/n8_pipeline.jl','experiments/n8_reuse.jl','experiments/raw_helpers.jl']
revision=run([*git,'rev-parse','HEAD'])
baseline='c2c0c8cc03129e1f00e83d6240d18a4d8fcee59c'
pipeline=source(baseline,'experiments/n8_pipeline.jl')
pipeline=pipeline.replace(b'function run_pipeline(model,N,output)\n',b'function run_pipeline(model,N,output;coupling=nothing)\n')
anchor=b'    prepare,theta=measured(()->model_preparation(model,N;operator_cache),"terms")\n'
pipeline=pipeline.replace(anchor,anchor+b'    isnothing(coupling) || (theta=coupling)\n')
pipeline=pipeline.replace(b'    run_pipeline(model,N,output)\n',b'    coupling=length(ARGS)>=4 ? parse(Float64,ARGS[4]) : nothing\n    run_pipeline(model,N,output;coupling)\n')
payload={
    'baseline/experiments/n8_pipeline.jl':pipeline,
    'baseline/models/SO5DQCP/src/blocks.jl':source(baseline,'models/SO5DQCP/src/blocks.jl'),
    'baseline/Manifest.toml':source(revision,'cluster/memory_Manifest.toml'),
}
for path in ('cluster/memory_final.sbatch','experiments/memory_final_full_residuals.jl'):
    payload['optimized/'+path]=source(revision,path)
for label,ref in (('baseline',baseline),('optimized',revision)):
    hashes=[]
    for path in files(ref):
        data=payload.get(label+'/'+path,source(ref,path))
        hashes.append(hashlib.sha256(data).hexdigest()+'  '+path)
    payload[label+'/production.sha256']=('\n'.join(hashes)+'\n').encode()
metadata=dict(baseline=baseline,optimized=revision,remote=dest,
    baseline_patch='Explicit coupling keyword/CLI only; no memory optimizations',
    profiles={'8':dict(cpus=16,mem='64G',V0=-.8904,node='example-node-256-1'),
              '9':dict(cpus=64,mem='256G',V0=-.915,node='example-node-384-3'),
              '10':dict(cpus=256,mem='0',exclusive=True,V0=-.9437,node='example-node-384-2')})
payload['campaign.json']=json.dumps(metadata,indent=2).encode()
payload['verify_sources.py']=(workspace/'review'/'alpha_verify_sources.py').read_bytes()
archive=workspace/'review'/'alpha_final_20260921_delta.tar'
with tarfile.open(archive,'w') as tar:
    for path,data in payload.items():
        entry=tarfile.TarInfo(path);entry.size=len(data);entry.mode=0o644
        tar.addfile(entry,io.BytesIO(data))
if '--verify-existing' not in sys.argv:
    run(['ssh','-o','BatchMode=yes','cluster-example',
        f'mkdir -p {q(dest)} && cp -a {q(base+"/m01/code")} {q(dest+"/baseline")} && cp -a {q(base+"/batch_c8/code")} {q(dest+"/optimized")}'])
run(['scp','-o','BatchMode=yes',str(archive),f'cluster-example:{dest}/delta.tar'])
run(['ssh','-o','BatchMode=yes','cluster-example',
    f'tar -xf {q(dest+"/delta.tar")} -C {q(dest)} && '
    f'python3 {q(dest+"/verify_sources.py")} {q(dest)} && '
    f'bash -n {q(dest+"/optimized/cluster/memory_final.sbatch")}'])
(workspace/'review'/'alpha_final_campaign.json').write_text(json.dumps(metadata,indent=2))
print(json.dumps(metadata))
