import json,pathlib,subprocess,textwrap
BASE=pathlib.Path(__file__).resolve().parent
raw=json.loads((BASE/'REMOTE_VECTOR_RAW_INVENTORY.json').read_text(encoding='utf-8'))
tiny=[]
for r in raw['points']:
    if r['N']<=9:
        tiny += [c['payload']['path'] for c in r['ground_caches'] if c['payload']['exists']]
remote='TINY='+repr(sorted(set(tiny)))+'\n'+textwrap.dedent(r'''
import pathlib,subprocess,tomllib,json,hashlib,os
P=pathlib.Path
R=P('/nfs/work/researcher/Tcc_v0.0.1_20261011')
script='using Serialization,TOML,SHA,LinearAlgebra; out=Any[]; for p in readlines(stdin); r=Dict{String,Any}("path"=>p); try; filesize(p)<2_000_000 || error("size cap"); x=open(deserialize,p); v=x.vector; r["dimension"]=length(v); r["norm"]=norm(v); r["vector_type"]=string(typeof(v)); r["vector_sha256"]=bytes2hex(sha256(reinterpret(UInt8,v))); r["g"]=x.g; r["target"]=x.target; r["C2"]=x.c2; r["selected_eigensolver_index"]=x.index; r["rh"]=x.rh; r["rc"]=x.rc; r["fields"]=string(propertynames(x)); r["status"]="selected_vector_deserialized_norm_and_bytes_checked_no_matvec"; catch e; r["error"]=sprint(showerror,e); end; push!(out,r); end; TOML.print(stdout,Dict("records"=>out))'
q=subprocess.run(['/cluster/releases/current/software/julia/1.11.7/bin/julia','--startup-file=no','--history-file=no','-e',script],input='\n'.join(TINY)+'\n',capture_output=True,text=True,timeout=60)
norms=tomllib.loads(q.stdout) if q.returncode==0 else {'error':q.stderr[:2000]}
def stat(p):
    p=P(p);r={'path':str(p),'exists':p.exists()}
    if p.exists():r.update(bytes=p.stat().st_size,mtime_ns=p.stat().st_mtime_ns)
    return r
alts=[]
patterns=[str(R/'results/*/*/blocks/s0_s0_L0/eig.ckpt/payload.jls'),str(R/'results/*/blocks/s0_s0_L0/eig.ckpt/payload.jls'),
    '/nfs/work/researcher/Zhou*/checkpoints/*/blocks/s0_s0_L0/eig.ckpt/payload.jls',
    '/nfs/work/researcher/Zhou*/checkpoints/*/segment_spaces.ckpt/payload.jls',
    '/nfs/work/researcher/Zhou*/inputs/*/segment_spaces.ckpt/payload.jls']
import glob
for pat in patterns:
    alts += [stat(p) for p in glob.glob(pat)]
cleanup=[]
needles=['N12_scan/cache','s0_s0_L0/eig.ckpt/payload.jls','segment_spaces.ckpt/payload.jls']
for base in ['cleanup','cleanup_20261013','cleanup_20261014']:
    for p in (R/'review'/base).glob('*'):
        if p.is_file() and p.stat().st_size<1_000_000 and ('deleted' in p.name or 'plan' in p.name):
            try:txt=p.read_text()
            except UnicodeError:continue
            matches=[line for line in txt.splitlines() if any(n in line for n in needles)]
            if matches:cleanup.append({'source':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'matches':matches})
archive=[]
for base in [R/'xfer',R/'review/cleanup_20261014',R/'review/cleanup_20261013',P('/nfs/work/researcher/Zhou005_N12Gstar_20261008')]:
    for p in base.glob('*'):
        if p.is_file() and any(str(p).endswith(s) for s in ['.tar','.tgz','.tar.gz','.tar.zst','.zst']):archive.append(stat(p))
sources={
    'tuning_v0114.jl':R/'code_v0114/v0114/Tcc_v0.0.1/src/tuning.jl',
    'tuning_v027.jl':R/'code_v027/v027/Tcc_v0.0.1/src/tuning.jl',
    'runner_v027.jl':R/'code_v027/v027/Tcc_v0.0.1/src/runner.jl',
    'sector_worker.jl':P('/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/code/sector_worker.jl'),
    'old_g_scan.jl':P('/nfs/work/researcher/Zhou_v0.0.3_so5n11_20260924/scripts/so5_g_scan.jl'),
    'n12_run_tuned_spectrum.jl':P('/nfs/work/researcher/Zhou005_N12Gstar_20261008/code/run_tuned_spectrum.jl')}
source_data={k:{'remote':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'text':p.read_text()} for k,p in sources.items()}
print(json.dumps({'small_selected_vectors':norms,'alternate_payloads_and_bases':alts,'cleanup_matches':cleanup,
    'bounded_archive_inventory':archive,'source_receipts':source_data,
    'search_scope':'direct glob patterns in known Tcc results and Zhou checkpoint/basis roots; no full tree descent or archive extraction'}))
''')
p=subprocess.run([r'C:\Windows\System32\OpenSSH\ssh.exe','-o','BatchMode=yes','-o','ConnectTimeout=12','ResearchCluster','/cluster/releases/current/software/python/3.13.15/bin/python3 -'],input=remote,capture_output=True,text=True,encoding='utf-8',timeout=180)
if p.returncode:raise RuntimeError(p.stderr)
d=json.loads(p.stdout)
(BASE/'REMOTE_VECTOR_SUPPLEMENT.json').write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf-8')
src=BASE/'source_receipts';src.mkdir(exist_ok=True)
for name,entry in d['source_receipts'].items():(src/name).write_text(entry['text'],encoding='utf-8')
print(json.dumps({'small_vector_records':len(d['small_selected_vectors'].get('records',[])),'alternate_payloads':len(d['alternate_payloads_and_bases']),'cleanup_files_matched':len(d['cleanup_matches']),'archives':d['bounded_archive_inventory']},indent=2))
