"""Stream syntax/helper checks to the existing runtime; no remote files or jobs."""
from pathlib import Path
import json
import shlex
import subprocess

ROOT=Path(__file__).resolve().parent
SSH=['C:/Windows/System32/OpenSSH/ssh.exe','-o','BatchMode=yes','ResearchCluster']

def check(name,command,data):
    r=subprocess.run(SSH+[command],input=data.encode('utf-8'),capture_output=True)
    item=dict(name=name,command=command,exit_code=r.returncode,stdout=r.stdout.decode('utf-8'),stderr=r.stderr.decode('utf-8'))
    if r.returncode:raise RuntimeError(json.dumps(item,ensure_ascii=False))
    return item

def main():
    results=[]
    julia='/cluster/releases/current/software/julia/1.11.7/bin/julia'
    parse='function walk(x); x isa Expr || return; x.head in (:error,:incomplete) && error(string(x)); foreach(walk,x.args); end; walk(Meta.parseall(read(stdin,String))); println("JULIA_PARSE_ALL_PASS")'
    code=(ROOT/'targeted_kk.jl').read_text(encoding='utf-8')
    results.append(check('julia_syntax',shlex.quote(julia)+' --startup-file=no --threads=1 -e '+shlex.quote(parse),code))
    selftest='push!(ARGS,"--self-test"); include_string(Main,read(stdin,String),"review_buffer.jl")'
    results.append(check('julia_helpers',shlex.quote(julia)+' --startup-file=no --threads=1 -e '+shlex.quote(selftest),code))
    results.append(check('sbatch_bash_syntax','bash -n',(ROOT/'targeted_N11.sbatch').read_text()))
    for name in ['restore_inputs.py','run_guarded.py']:
        cmd='python3 -c '+shlex.quote('import ast,sys; ast.parse(sys.stdin.read()); print("PYTHON_AST_PASS")')
        results.append(check('cluster_python_'+name,cmd,(ROOT/name).read_text()))
    api='include("/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"); using .Tcc; @assert string(Tcc.TCC_VERSION)=="0.2.7"; @assert all(s->isdefined(Tcc,s),[:edge_arrays,:kk_terms,:kk_classify,:_checked_load,:_ckpt_sha,:window_gate,:BuildCompSpace,:SegLibrary]); println("FROZEN_API_PASS ",Tcc.tree_digest(dirname(pathof(Tcc))))'
    # The module was included directly, so pathof(Tcc) need not exist.
    api=api.replace('dirname(pathof(Tcc))','"/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src"')
    api+='; M=[.1 0.;0. .2]; G=zeros(2,2,2); G[1,1,:]=[.01,.04]; e=(lf=1,target_E=[1.,1.],target_C2=[15.,20.],target_frontier=4.,energy_atol=1e-8,target_parities=[0],overlaps=[M,zeros(2,2)],image_gram=G); s=(E=[2.,3.],C2=[15.,20.],parity=[0,0]); ch=Tcc.kk_classify([e],s,0,[1.,0.]); @assert length(ch)==2; @assert all(x->x.status=="finite_saved_window_complete_K_action",ch); @assert isapprox(ch[1].K2[1,1],.03); @assert isapprox(ch[2].K2[1,1],.12); println("CASIMIR_15_20_SYNTHETIC_COVERAGE_PASS")'
    command='source /nfs/work/researcher/Tcc_v0.0.1_20261011/env.sh; "$JULIA" --startup-file=no --threads=1 --project="$TCC_PROJECT" -e '+shlex.quote(api)
    results.append(check('frozen_api_only',command,''))
    report=dict(checks=results,remote_files_written=False,cluster_job_submitted=False,
                vector_payloads_loaded=False,scientific_contractions_run=False)
    (ROOT/'RUNTIME_CHECKS.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(report,ensure_ascii=False,indent=2))

if __name__=='__main__':main()
