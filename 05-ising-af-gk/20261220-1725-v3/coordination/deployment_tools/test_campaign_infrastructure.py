"""Synthetic bytes, paths and scheduler records only; no scientific module imports."""
import copy
import hashlib
import importlib.util
import json
import os
from pathlib import Path, PurePosixPath
import sys
import subprocess
import tempfile
import time
from types import SimpleNamespace
import prepare_remote as prep
import render_preflight
import node_preflight

HERE=Path(__file__).resolve().parent

def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module

def main():
    checks=[]
    observer_timeout=None
    def check(name,value):
        assert value,name
        checks.append(name)
    def rejects(name,call):
        try:call()
        except (ValueError,FileExistsError,RuntimeError):checks.append(name)
        else:raise AssertionError(name)
    budget=dict(partition='synthetic',cpus_per_task=1,memory='1G',walltime='00:01:00')
    partial={}
    try:
        node_preflight.captured_process([sys.executable,'-B','-u','-c',
            'import sys,time;print("synthetic-stdout",flush=True);print("synthetic-stderr",file=sys.stderr,flush=True);time.sleep(30)'],
            partial,'synthetic-timeout',timeout=0.5)
    except subprocess.TimeoutExpired:pass
    else:raise AssertionError('dummy timeout did not fail')
    check('preflight_timeout_preserves_stage',partial['timed_out'] and partial['stage']=='synthetic-timeout' and partial['returncode'] is None)
    check('preflight_timeout_preserves_both_streams',bytes.fromhex(partial['stdout_hex']).strip()==b'synthetic-stdout' and bytes.fromhex(partial['stderr_hex']).strip()==b'synthetic-stderr')
    sys.path.insert(0,str(HERE.parent/'custodian_tools'))
    launch=load('synthetic_launch',HERE.parent/'custodian_tools/launch.py')
    with tempfile.TemporaryDirectory(prefix='infrastructure-only-') as temp:
        folder=Path(temp)
        selection=dict(schema='compute-preflight-selection/1',process='preflight-passed',
                       bundle_sha256='a'*64,python='/synthetic/runtime/bin/python',
                       constraint='epyc9755',node='epyc9755-synthetic',job='42',sealed_sha256='b'*64)
        selected=folder/'selection.json';selected.write_bytes(prep.encoded(selection))
        selected_hash=prep.sha(selected.read_bytes())
        _,node=prep.node_selection(selected,selected_hash,'a'*64,selection['python'])
        check('registered_node_selected',node['node']==selection['node'])
        rejects('node_selection_wrong_digest',lambda:prep.node_selection(selected,'c'*64,'a'*64,selection['python']))
        bad=dict(selection,process='preflight-failed');selected.write_bytes(prep.encoded(bad))
        rejects('failed_preflight_cannot_select_node',lambda:prep.node_selection(selected,prep.sha(selected.read_bytes()),'a'*64,selection['python']))
        production=prep.render_script(PurePosixPath('/synthetic/run'),'mc','d'*64,budget,selection['python'],selection['node'])
        preflight=render_preflight.render('/synthetic/bundle','a'*64,'/synthetic/private/preflight',selection['python'],budget)
        check('both_scripts_constraint',all('#SBATCH --constraint=epyc9755' in script for script in (production,preflight)))
        check('production_pins_actual_node','#SBATCH --nodelist=epyc9755-synthetic' in production and 'hostname -s' in production)
        check('preflight_does_not_guess_node','--nodelist=' not in preflight)
        check('no_requeue_both_scripts',all('#SBATCH --no-requeue' in script for script in (production,preflight)))
        check('runtime_path_no_v1',all('/synthetic/runtime/bin/python' in script and '_20261220_ops' not in script for script in (production,preflight)))
        config=dict(schema='custodian-config/2',constraint='epyc9755',ops='/synthetic/ops',run='/synthetic/run',
                    root='/synthetic/custodian',bundle='/synthetic/bundle',python=selection['python'],node=selection['node'],
                    bundle_sha256='a'*64,registration_sha256='e'*64,jobs=dict(mc='43',ed='44',preflight='42'),
                    preflight=dict(directory='/synthetic/private/preflight',scheduler_path='/synthetic/pf.txt',scheduler_sha256='f'*64,box_sha256='b'*64),
                    node_selection=dict(path='/synthetic/private/preflight/node-selection.json',sha256=selected_hash),
                    scope_member='evidence/reviews/0-SCOPE.md',deployment_resources={r:dict(budget) for r in ('mc','ed','audit','preflight')})
        config_file=folder/'config.json'
        def configure(value):
            config_file.write_bytes(prep.encoded(value))
            return launch.configure(config_file,prep.sha(config_file.read_bytes()))
        configure(config)
        check('custodian_explicit_identity',launch.NODE==selection['node'] and launch.JOBS==dict(mc='43',ed='44') and launch.OUT==launch.ROOT/'once')
        rejects('config_wrong_digest',lambda:launch.configure(config_file,'0'*64))
        bad=copy.deepcopy(config);bad['node']='other-node'
        rejects('custodian_wrong_node_feature',lambda:configure(bad))
        bad=copy.deepcopy(config);bad['jobs']['ed']='43'
        rejects('custodian_duplicate_job',lambda:configure(bad))
        bad=copy.deepcopy(config);bad['run']='/synthetic/../run'
        rejects('custodian_dotdot_path',lambda:configure(bad))
        configure(config)
        def scheduler_record(state='COMPLETED'):
            return ('JobId=43 JobState='+state+' ExitCode=0:0 Requeue=0 Restarts=0 NodeList='+launch.NODE+
                    ' Command='+str(launch.RUN/'scripts/mc.sbatch')+' StdOut='+str(launch.RUN/'private/mc/43.stdout')+
                    ' StdErr='+str(launch.RUN/'private/mc/43.stderr')+' Partition=synthetic CPUs/Task=1 NumTasks=1 TimeLimit=00:01:00 ReqTRES=cpu=1,mem=1G Features=epyc9755\n').encode()
        check('scheduler_budget_from_config',launch.scheduler(scheduler_record(),'mc','43')['state']=='COMPLETED')
        rejects('scheduler_wrong_feature',lambda:launch.scheduler(scheduler_record().replace(b'Features=epyc9755',b'Features=other'),'mc','43'))
        rejects('scheduler_running',lambda:launch.scheduler(scheduler_record('RUNNING'),'mc','43'))
        if os.name=='posix':
            custody=folder/'custodian';custody.mkdir(mode=0o700)
            audit_config=copy.deepcopy(config)
            audit_config['root']=str(custody)
            config_path=custody/'config.json';config_path.write_bytes(prep.encoded(audit_config))
            launcher=custody/'launch.py';launcher.write_bytes((HERE.parent/'custodian_tools/launch.py').read_bytes())
            renderer=load('synthetic_render_audit',HERE.parent/'custodian_tools/render_audit.py')
            audit_script=renderer.render(config_path,prep.sha(config_path.read_bytes()),launcher,prep.sha(launcher.read_bytes()),'1'*64)
            check('audit_same_node_constraint_runtime',all(token in audit_script for token in ('#SBATCH --constraint=epyc9755','#SBATCH --nodelist=epyc9755-synthetic','/synthetic/runtime/bin/python')))
            check('audit_config_authorization_hashes_pinned',prep.sha(config_path.read_bytes()) in audit_script and '1'*64 in audit_script and prep.sha(launcher.read_bytes()) in audit_script)
            for name,script in (('preflight',preflight),('production',production),('audit',audit_script)):
                result=subprocess.run(['bash','-n'],input=script.encode(),capture_output=True)
                check(name+'_shell_syntax',result.returncode==0)
            sys.path.insert(0,str(HERE.parent/'custody_tools'))
            watcher=load('synthetic_watch',HERE.parent/'custody_tools/watch_terminal.py')
            run=folder/'run';run.mkdir()
            def observed(state,code=0):
                raw=f'JobId=45 JobState={state} ExitCode=0:0 Command={run}/scripts/ed.sbatch StdOut={run}/private/ed/45.stdout StdErr={run}/private/ed/45.stderr\n'.encode()
                return SimpleNamespace(stdout=raw,stderr=b'',returncode=code)
            queue=iter([observed('RUNNING'),observed('COMPLETED')])
            observation=watcher.watch(run,'ed','45',folder/'observer',0.01,lambda:next(queue),lambda _:None)
            check('observer_terminal_bytes_pinned',watcher.sha(Path(observation['record_path']).read_bytes())==observation['record_sha256'])
            check('observer_all_query_streams_preserved',all((folder/'observer'/n).is_file() for n in ('00000000.stdout','00000000.stderr','00000001.stdout','00000001.stderr','TERMINAL.json')))
            rejects('observer_never_overwrites',lambda:watcher.watch(run,'ed','45',folder/'observer',1,lambda:observed('COMPLETED')))
            rejects('purged_record_does_not_infer_terminal',lambda:watcher.watch(run,'ed','45',folder/'purged',1,lambda:observed('UNKNOWN',1)))
            check('purged_failure_preserved',(folder/'purged/FAILED.json').is_file() and not (folder/'purged/TERMINAL.json').exists())
            def timeout_query():
                raise subprocess.TimeoutExpired(['synthetic-scheduler'],0.5,output=b'synthetic-partial-record',stderr=b'synthetic-partial-diagnostic')
            try:watcher.watch(run,'ed','45',folder/'timeout',1,timeout_query)
            except subprocess.TimeoutExpired:checks.append('observer_timeout_fails')
            else:raise AssertionError('observer timeout accepted')
            check('observer_timeout_preserves_streams',(folder/'timeout/00000000.stdout').read_bytes()==b'synthetic-partial-record' and (folder/'timeout/00000000.stderr').read_bytes()==b'synthetic-partial-diagnostic')
            meta=json.loads((folder/'timeout/00000000.json').read_bytes())
            check('observer_timeout_preserves_stage',meta['timed_out'] and meta['stage']=='scheduler-query' and (folder/'timeout/FAILED.json').is_file() and not (folder/'timeout/TERMINAL.json').exists())
            observer_timeout=dict(metadata=meta,stdout_hex=(folder/'timeout/00000000.stdout').read_bytes().hex(),stderr_hex=(folder/'timeout/00000000.stderr').read_bytes().hex())
    report=dict(kind='infrastructure_only',synthetic_only=True,no_science_imports=True,checks=checks,
                synthetic_process_timeout=partial,synthetic_scheduler_timeout=observer_timeout)
    path=HERE/('campaign-synthetic-'+str(time.time_ns())+'.json');path.write_text(json.dumps(report,indent=2))
    print(json.dumps(dict(process='synthetic-campaign-passed',checks=len(checks),report=str(path))))

if __name__=='__main__':main()
