"""One-time cutover after re-executed actual scientific/performance gates."""
import argparse,hashlib,json,os,re,subprocess,time,tomllib
from pathlib import Path
ROOT=Path('/nfs/work/researcher/Zhou005_N11CPUOpt_20261010')
OLD=Path('/nfs/work/researcher/Zhou005_N11Complete_20261010')
EXPECTED=dict(JobId='3264',JobName='Zhou005_N11_FullKK_HighOPE',UserId='researcher(1000)',SubmitTime='2026-10-10T19:00:03',Command=str(OLD/'deploy/production.sbatch'),WorkDir=str(OLD))
TERMINAL={'COMPLETED','CANCELLED','FAILED','TIMEOUT','OUT_OF_MEMORY','NODE_FAIL','PREEMPTED'}
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(8*1024**2),b''):h.update(b)
    return h.hexdigest()
def run(cmd):return subprocess.run(cmd,check=True,text=True,capture_output=True).stdout
def need(x,m):
    if not x:raise RuntimeError(m)
def read(p):return tomllib.loads(Path(p).read_text())
def tree(root):
    paths=sorted(Path(root).rglob('*.jl'),key=lambda p:p.relative_to(root).as_posix())
    return hashlib.sha256('\n'.join(p.relative_to(root).as_posix()+':'+sha(p) for p in paths).encode()).hexdigest()
def job():
    s=run(['scontrol','show','job','3264','-o'])
    fields=dict(re.findall(r'(?:^| )(\w+)=([^ ]*)',s.strip()))
    need(all(fields.get(k)==v for k,v in EXPECTED.items()),'Old Slurm job identity changed; refuse cutover')
    return fields
def snapshots():
    records={}
    for sidecar in (OLD/'production/results').rglob('sha256.txt'):
        payload=sidecar.parent/'payload.jls'
        if not payload.exists() or not sidecar.parent.name.endswith('.ckpt'):continue
        expected=sidecar.read_text().strip()
        need(sha(payload)==expected,'Old checkpoint is not complete/authenticated')
        records[str(payload.relative_to(OLD))]=expected
    return records
def adapter_gate(validation):
    for n,pairs in ((4,7),(6,14)):
        audit=validation/f'N{n}_opt_audit/audit.json';identity=validation/f'N{n}_opt_identity/report.json'
        a=json.loads(audit.read_text());q=json.loads(identity.read_text())
        current=hashlib.sha256((tree(ROOT/'production/code')+'|import='+sha(ROOT/'migration/CheckpointImport.jl')).encode()).hexdigest()
        need(a['code_sha256']==current and a['profile_sha256']==sha(validation/f'candidate_N{n}/profile.toml') and a['input_export_sha256']==sha(validation/f'N{n}_opt_export.json'),'LowN audit from another code/profile/export')
        need(a['status']=='smoke_numerical_pass' and a['N']==n and a['edge_count']==pairs,'Independent lowN adapter gate')
        need(q['status']=='finite_N_new_target_identity_and_mapped_descendant_join_pass' and q['source_audit_sha']==sha(audit),'LowN identity joins another audit')
        need(q['script_sha']==sha(ROOT/'ope/new_target_identity.py'),'Identity source changed')
        for name,expected in q['output_sha256'].items():need(sha(identity.parent/name)==expected,'Identity output changed')
        for name,expected in a['output_sha256'].items():need(sha(audit.parent/name)==expected,'LowN audited result changed')
        need(a['verifier_sha256']==sha(ROOT/'audit/audit_new.py') and a['exporter_sha256']==sha(ROOT/'audit/export_new_kk.jl'),'Adapter source changed')
def postprocess_gate():
    import sys
    sys.path.insert(0,str(ROOT/'ope'))
    from atlas_join import Atlas,regressions,validate_export_manifest
    validate_export_manifest(OLD/'audit/results_final')
    anchors=OLD/'inputs/anchors'
    pins={'n11_four_paper_channels.csv':'6c3bcd2f2d565c406080be13b984675944e8aaa2cfb8109a27c30f93f2e4ba78','paper_phi_phi_J.csv':'4b4b4b5c60c0defb191684ff34506432cc7bbe70ba4595cd400a02cc6aca2b12'}
    for name,digest in pins.items():need(sha(anchors/name)==digest,'Historical OPE anchor changed')
    atlas=Atlas('/nfs/work/researcher/ZhouOPE_N11FullAtlas_20260924/results')
    regressions(atlas,anchors)
def main():
    p=argparse.ArgumentParser();p.add_argument('action',choices=['prepare','stop']);p.add_argument('benchmark_job',type=int);p.add_argument('profile',type=Path);a=p.parse_args()
    need(os.environ.get('SLURM_JOB_ID'),'Compute allocation required')
    validation=ROOT/f'validation/job-{a.benchmark_job}';bench=ROOT/f'benchmark/results/job-{a.benchmark_job}';gate=bench/'acceptance.toml'
    out=ROOT/f'receipts/continuation-{os.environ["SLURM_JOB_ID"]}';out.mkdir(exist_ok=True)
    if a.action=='prepare':
        run(['sha256sum','-c',str(ROOT/'core_deployment.sha256')])
        run(['sha256sum','-c',str(ROOT/'continuation_deployment.sha256')])
        run([os.environ['PYTHON'],str(ROOT/'deploy/package_gate.py'),str(ROOT),str(out/'package.json')])
        adapter_gate(validation)
        postprocess_gate()
        run([os.environ['PYTHON'],str(ROOT/'review/aggregate_lowN.py'),str(validation/'manifest.json'),str(out/'scientific_recheck.toml'),'--candidate-code',str(ROOT/'production/code'),'--reference-code',str(ROOT/'reference/production/code')])
        need(read(out/'scientific_recheck.toml')==read(validation/'scientific_acceptance.toml'),'Scientific evidence changed')
        run([os.environ['PYTHON'],str(ROOT/'benchmark/assess.py'),str(bench),str(bench/'comparisons'),str(validation/'scientific_acceptance.toml'),str(out/'performance_recheck.toml'),'--candidate-code',str(ROOT/'production/code'),'--reference-code',str(ROOT/'reference/production/code'),'--old-profile',str(ROOT/'production/profile.baseline.toml')])
        accepted=read(gate);need(read(out/'performance_recheck.toml')==accepted,'Performance evidence changed')
        need(sha(OLD/'production/profile.toml')==sha(ROOT/'production/profile.baseline.toml'),'Old producer profile changed')
        need(tree(OLD/'production/code')==tree(ROOT/'reference/production/code'),'Actual old producer source changed')
        need(job()['JobState'] in {'RUNNING','COMPLETING'}|TERMINAL,'Unexpected old job state')
        pins=read(ROOT/'migration/frozen_source_manifest.toml')['sha256'];source=read(ROOT/'production/profile.toml')['source_root']
        for name,digest in pins.items():need(sha(Path(source)/name)==digest,'Original frozen source changed')
        from importlib.util import spec_from_file_location,module_from_spec
        spec=spec_from_file_location('assessor',ROOT/'benchmark/assess.py');module=module_from_spec(spec);spec.loader.exec_module(module)
        profile=read(ROOT/'production/profile.toml');profile['action_threads']=accepted['selected_action_threads'];profile['import_acceptance_manifest']=str(gate);profile['import_source_job_id']='3264'
        need(not a.profile.exists(),'Refuse existing continuation profile')
        a.profile.write_text(module.dump_toml(profile))
        (out/'prepared.json').write_text(json.dumps(dict(status='rechecked_all_gates',benchmark_job=a.benchmark_job,gate_sha256=sha(gate),profile=str(a.profile),profile_sha256=sha(a.profile),old_job=job()),indent=2)+'\n')
    else:
        prep=json.loads((out/'prepared.json').read_text());need(prep['gate_sha256']==sha(gate) and prep['profile_sha256']==sha(a.profile),'Prepared acceptance/profile changed')
        run(['sha256sum','-c',str(ROOT/'core_deployment.sha256')])
        run(['sha256sum','-c',str(ROOT/'continuation_deployment.sha256')])
        need(tree(OLD/'production/code')==tree(ROOT/'reference/production/code') and sha(OLD/'production/profile.toml')==sha(ROOT/'production/profile.baseline.toml'),'Old producer changed during preliminary import')
        # Import must succeed before stopping the old writer. All writes are in
        # the new directory, and original producer payloads remain untouched.
        batches=list((Path(read(a.profile)['output_root'])/'migration').glob('*.toml'))
        need(batches and all(read(b)['status']=='completed' and read(b)['acceptance_manifest_sha256']==prep['gate_sha256'] and read(b)['source_root']==str(OLD/'production/results') and read(b)['destination_root']==read(a.profile)['output_root'] and len(read(b)['entries'])>0 for b in batches),'No successful authenticated preliminary import')
        config=run(['scontrol','show','config']);need(re.search(r'ProctrackType\s*=\s*proctrack/cgroup',config) is not None,'Cannot prove whole-job process cleanup')
        before=job()
        if before['JobState'] not in TERMINAL:run(['scancel','3264'])
        for _ in range(120):
            final=job()
            if final['JobState'] in TERMINAL and '3264' not in run(['squeue','-h','-j','3264','-o','%i']):break
            time.sleep(5)
        else:raise RuntimeError('Old writer cleanup not confirmed; refuse final import')
        # Slurm terminal state plus empty queue under proctrack/cgroup confirms
        # tracked processes were reaped. Then authenticate a stable final set.
        first=snapshots();time.sleep(5);second=snapshots();need(first==second,'Old checkpoint set still changing')
        (out/'old_writer_stopped.json').write_text(json.dumps(dict(status='terminal_cgroup_cleanup_and_stable_final_checkpoint_set',old_job=final,preimport_before_stop=True,checkpoint_sha256=second),indent=2)+'\n')
    print(json.dumps(dict(status='passed',action=a.action,receipt_root=str(out))))
if __name__=='__main__':main()
