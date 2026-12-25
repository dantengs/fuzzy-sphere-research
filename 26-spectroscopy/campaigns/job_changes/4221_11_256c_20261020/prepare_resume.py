"""Prepare an isolated, checkpoint-only N11 continuation. Never submits or cancels."""
from pathlib import Path
import hashlib,json,subprocess,datetime

BASE=Path('/nfs/work/researcher/Tcc_XY_Missing_20261017')
LEGACY=BASE/'stageB/half/N11'
ROOT=BASE/'resource_changes/N11_L4raw_KK3_256c_20261020'
FROZEN=Path('/nfs/work/researcher/Tcc_v0.0.1_20261011')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
original=BASE/'code/xy_half_extend.jl'
if sha(original)!='53d551e21b158eca553340f548e74619d0a5ad207c52100fa4b260b621904800':
    raise ValueError('Original adapter identity changed')
if ROOT.exists():raise FileExistsError('Do not overwrite an existing preparation')
for L in range(5):
    for name in ('payload.jls','sha256.txt'):
        if not (LEGACY/f'windows/L{L}.ckpt'/name).is_file():raise ValueError('Missing saved raw window')
ROOT.mkdir(parents=True);(ROOT/'output/windows').mkdir(parents=True);(ROOT/'logs').mkdir()
(ROOT/'output/segment.ckpt').symlink_to(LEGACY/'segment.ckpt',target_is_directory=True)
for L in range(5):(ROOT/f'output/windows/L{L}.ckpt').symlink_to(LEGACY/f'windows/L{L}.ckpt',target_is_directory=True)
manifest='legacy_script = '+json.dumps(str(original))+'\n\n[input_binding]\n'+(LEGACY/'input_binding.toml').read_text()+'\n[window_sha]\n'
for L in range(5):manifest+=json.dumps(f'L{L}')+' = '+json.dumps((LEGACY/f'windows/L{L}.ckpt/sha256.txt').read_text().strip())+'\n'
(ROOT/'window_import_manifest.toml').write_text(manifest)
source=original.read_text()
prefix='''# Resource continuation: raw L<=4, complete local KK/OPE L<=3; no L5.
kk_lmax=parse(Int,get(ENV,"XY_MAX_KK_L","3"));raw_lmax=kk_lmax+1
0<=kk_lmax<=3 || error("This continuation forbids raw L5")
function stageb_binding_compatible(saved,expected,allowed)
    saved==expected && return true
    saved==allowed || return false
    all(k=="script_sha" || (haskey(expected,k) && expected[k]==v) for (k,v) in saved)
end
'''
source=prefix+source
def replace(a,b):
    global source
    if source.count(a)!=1:raise ValueError('Nonunique source transformation: '+a)
    source=source.replace(a,b)
replace('using LinearAlgebra\n    v=', '''using LinearAlgebra
    @assert kk_lmax==3 && raw_lmax==4
    prior=Dict("g"=>1.0,"script_sha"=>"old","raw_dmax"=>6.8)
    now=merge(prior,Dict("script_sha"=>"new","projection_Lmax"=>3))
    @assert stageb_binding_compatible(prior,now,prior)
    @assert stageb_binding_compatible(now,now,prior)
    @assert !stageb_binding_compatible(merge(prior,Dict("g"=>2.0)),now,prior)
    @assert !stageb_binding_compatible(prior,merge(now,Dict("raw_dmax"=>6.6)),prior)
    println("RESUME_BINDING_FIXTURES_PASS (positive/exact/changed-g/changed-window)")
    v=''')
replace('cs=Dict(L=>Tcc.BuildCompSpace(ss,qn,2L) for L in 0:5)','cs=Dict(L=>Tcc.BuildCompSpace(ss,qn,2L) for L in 0:raw_lmax)')
replace('binding_path=joinpath(out,"input_binding.toml")','''reuse_path=ENV["XY_WINDOW_IMPORT_MANIFEST"]
reuse=TOML.parsefile(reuse_path);reuse_binding=reuse["input_binding"]
Tcc.file_digest(reuse["legacy_script"])==reuse_binding["script_sha"] || error("Legacy producer changed")
binding["projection_Lmax"]=kk_lmax;binding["raw_Lmax"]=raw_lmax
binding["window_import_manifest_sha"]=Tcc.file_digest(reuse_path)
raw_catalog_rows=Any[]
binding_path=joinpath(out,"input_binding.toml")''')
replace('for L in 0:5\n    path=windowpath(L)','''for L in 0:raw_lmax
    path=windowpath(L)
    isdir(path) || error("Checkpoint-only continuation will not solve missing L$L")
    String(Tcc._ckpt_sha(path))==reuse["window_sha"]["L$L"] || error("Imported raw window SHA changed")''')
replace('w.input_binding==binding || error("Cached StageB window identity/frontier mismatch")','stageb_binding_compatible(w.input_binding,binding,reuse_binding) || error("Cached StageB window identity/frontier mismatch")')
replace('println("STAGEB_WINDOW_REUSE N=$N sector=$sector L=$L states=$(length(w.energy))");flush(stdout)','''for i in eachindex(w.energy)
            push!(raw_catalog_rows,(N,sector,L,i,w.energy[i],Delta(w.energy[i]),w.c2[i],w.pseg[i],String(Tcc._ckpt_sha(path))))
        end
        println("STAGEB_WINDOW_REUSE N=$N sector=$sector L=$L states=$(length(w.energy))");flush(stdout)''')
replace('vacfactor=anchor_P*w0.pseg[j];integer0=nothing;w0=nothing;GC.gc()','''vacfactor=anchor_P*w0.pseg[j];integer0=nothing;w0=nothing;GC.gc()
Tcc._csv(joinpath(out,"raw_spectrum_Lle4.csv"),["N","sector","L","raw_index","energy","Delta","C2","pseg","window_sha","P"],
    [(r...,r[8]*vacfactor*(-1)^r[3]) for r in raw_catalog_rows])
println("RAW_SPECTRUM_IMPORTED rows=$(length(raw_catalog_rows)); L4 KK intentionally unavailable without L5");flush(stdout)''')
replace('for li in 0:4','for li in 0:kk_lmax')
replace('for l in 0:4\n    tgt=projected(l,6.6)','for l in 0:kk_lmax\n    tgt=projected(l,6.6)')
replace('"spin_max"=>4,"KK_target_spin_max"=>5','"spin_max"=>kk_lmax,"KK_target_spin_max"=>raw_lmax,"raw_L4_preserved"=>true,"projected_L4_status"=>"not_computed_user_excluded_required_L5"')
(ROOT/'xy_half_resume.jl').write_text(source)
bind='''import os,sys,json
chosen={}
for cpu in sorted(os.sched_getaffinity(0)):
 p=f"/sys/devices/system/cpu/cpu{cpu}/topology/"
 key=(open(p+"physical_package_id").read().strip(),open(p+"core_id").read().strip())
 chosen.setdefault(key,cpu)
if len(chosen)!=256:raise RuntimeError(f"Expected256 physical cores, got{len(chosen)}")
os.sched_setaffinity(0,set(chosen.values()))
record=dict(physical_cores=256,logical_cpus_selected=sorted(os.sched_getaffinity(0)),one_thread_per_core=True)
print(json.dumps(record),flush=True)
with open(sys.argv[1],"w") as f:json.dump(record,f,indent=2)
os.execv(sys.argv[2],sys.argv[2:])
'''
(ROOT/'bind_physical.py').write_text(bind)
job=f'''#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --hint=nomultithread
#SBATCH --constraint=epyc9755
#SBATCH --mem=300G
#SBATCH --time=5-00:00:00
#SBATCH --job-name=XYhalf_N11_KK3_256c
#SBATCH --output={ROOT}/logs/resume-%j.out
set -euo pipefail
R={BASE}
P={ROOT}
B={FROZEN}
source "$B/env.sh"
test "$(cat "$B/code_v027/COMMIT")" = 232da369f399e6ec09574dc5f1a67df1e6352a6a
cd "$R"
sha256sum -c locked_stageB.sha256
cd "$P"
sha256sum -c resume.sha256
export TCC_GIT_COMMIT=232da369f399e6ec09574dc5f1a67df1e6352a6a
export TCC_SOURCE_FILE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=256
export XY_MEMORY_LIMIT_BYTES=$((SLURM_MEM_PER_NODE * 1024 * 1024 * 85 / 100))
export XY_KK_SOURCE_DMAX=6.8 XY_MAX_KK_L=3
export XY_WINDOW_IMPORT_MANIFEST="$P/window_import_manifest.toml"
exec 9>"$R/stageB_half_N11.lock"
flock -n 9 || exit 23
python3 "$P/bind_physical.py" "$P/affinity-${{SLURM_JOB_ID}}.json" "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=256 \\
 "$P/xy_half_resume.jl" "$R/inputs/N11/coverage_run.toml" "$P/output" "$B/results/ope3_20261012/N11" half 384
python3 "$R/code/verify_stageB.py" "$P/output"
sha256sum -c resume.sha256
echo RESUME_256C_ALL_PASS
'''
(ROOT/'resume_256c.sbatch').write_text(job)
names=['xy_half_resume.jl','window_import_manifest.toml','bind_physical.py','resume_256c.sbatch']
(ROOT/'resume.sha256').write_text(''.join(sha(ROOT/n)+'  '+n+'\n' for n in names))
receipt=dict(status='PREPARED_NOT_SUBMITTED',root=str(ROOT),old_job='4221_11',physical_cores=256,raw_Lmax=4,projected_Lmax=3,excluded='L5 raw and complete L4 KK/OPE',original_source_sha=sha(original),files={n:sha(ROOT/n) for n in names},time=datetime.datetime.now().isoformat())
(ROOT/'preparation_receipt.json').write_text(json.dumps(receipt,indent=2))
print(json.dumps(receipt,indent=2))
