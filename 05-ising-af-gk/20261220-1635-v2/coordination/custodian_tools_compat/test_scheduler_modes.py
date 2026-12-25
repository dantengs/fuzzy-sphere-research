"""Synthetic lock-provenance fixtures only; no run(), keys, outputs or role imports."""
import copy
import importlib.util
import json
from pathlib import Path
import time

def main():
    path=Path(__file__).with_name('launch.py')
    spec=importlib.util.spec_from_file_location('synthetic_custodian_launcher',path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    digest='a'*64
    base={'scheduler_initial_sha256':digest,'scheduler_final_sha256':digest}
    archive=dict(base,capture_revision='capture-lock/2',scheduler_observation_mode='archived',
                 scheduler_record_source={'registered_path':'/synthetic/registered-job.txt',
                   'registered_sha256':digest,'origin':'synthetic independent registration',
                   'scope':'independently registered archived terminal observation; no current scheduler state assertion'})
    checks=[]
    def passed(name,lock,ref,mode):
        result=module.scheduler_observation(lock,ref)
        assert result['scheduler_observation_mode']==mode
        checks.append(name)
    def rejected(name,lock,ref):
        try:module.scheduler_observation(lock,ref)
        except ValueError:checks.append(name)
        else:raise AssertionError(name)
    passed('reviewed_legacy_live',base,{},'live')
    live=dict(base,capture_revision='capture-lock/2',scheduler_observation_mode='live',scheduler_record_source=None)
    passed('reviewed_v2_live',live,{},'live')
    passed('archived_with_independent_registration',archive,{'scheduler_sha256':digest},'archived')
    rejected('archived_missing_external_registration',archive,{})
    rejected('archived_wrong_external_registration',archive,{'scheduler_sha256':'b'*64})
    for field in ('scheduler_initial_sha256','scheduler_final_sha256'):
        value=copy.deepcopy(archive);value[field]='b'*64
        rejected('archive_'+field+'_mismatch',value,{'scheduler_sha256':digest})
    value=copy.deepcopy(archive);value['scheduler_record_source']['registered_sha256']='b'*64
    rejected('source_digest_mismatch',value,{'scheduler_sha256':digest})
    value=copy.deepcopy(archive);value['capture_revision']='capture-lock/unknown'
    rejected('unknown_revision',value,{'scheduler_sha256':digest})
    value=copy.deepcopy(archive);value['scheduler_observation_mode']='guessed'
    rejected('unknown_mode',value,{'scheduler_sha256':digest})
    value=copy.deepcopy(live);value['scheduler_record_source']=archive['scheduler_record_source']
    rejected('live_with_archived_source_claim',value,{})
    rejected('live_with_archive_authorization',live,{'scheduler_sha256':digest})
    value=dict(base,scheduler_observation_mode='live')
    rejected('partial_provenance_not_legacy',value,{})
    folder=path.parent/('synthetic-modes-'+str(time.time_ns()));folder.mkdir()
    import hashlib
    report={'kind':'infrastructure_only','dummy_lock_fixtures_only':True,'checks':checks,
            'launcher_sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
    output=folder/'REPORT.json';output.write_text(json.dumps(report,indent=2))
    print(json.dumps({'process':'synthetic-modes-passed','checks':len(checks),'report':str(output)}))

if __name__=='__main__':main()
