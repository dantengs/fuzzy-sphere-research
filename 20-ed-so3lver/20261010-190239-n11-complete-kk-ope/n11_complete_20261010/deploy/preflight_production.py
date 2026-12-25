"""Bind production to actual accepted compute-node tests and exact source bytes."""
import argparse
import hashlib
import json
from pathlib import Path

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('--job-id',required=True);a=p.parse_args()
    pin=json.loads((a.root/'inputs/accepted_integration.json').read_text())
    required={'production/profile.toml','ope/frozen_input_identity.json',
              'audit/audit_v1.py','audit/audit_new.py','audit/export_new_kk.jl',
              'ope/atlas_join.py','ope/new_target_identity.py','ope/run_postprocess.py',
              'deploy/environment.sh','deploy/resource_monitor.py','deploy/physical_affinity.py',
              'deploy/pin_stable_package.py','deploy/preflight_production.py',
              'deploy/run_production.sh','deploy/production.sbatch'}
    required.update(f.relative_to(a.root).as_posix() for f in (a.root/'production/code').rglob('*.jl'))
    if not required.issubset(pin['accepted_code_sha256']):
        raise RuntimeError('Incomplete mandatory production source pins')
    acceptance=Path(pin['acceptance_path'])
    if sha(acceptance)!=pin['acceptance_sha256'] or json.loads(acceptance.read_text())['status']!='passed':
        raise RuntimeError('Compute-node integration acceptance differs')
    for name,digest in pin['accepted_code_sha256'].items():
        if sha(a.root/name)!=digest:
            raise RuntimeError('Changed code after numerical acceptance: '+name)
    record=dict(status='production_preflight_pass',job_id=a.job_id,N=11,g=.9753477137817606,
                numeric_job=3259,integration_job=pin['integration_job'],integration_acceptance_sha256=pin['acceptance_sha256'],
                saved_source_count=739,source_angular_momenta=[0,1,2],target_angular_momenta=[0,1,2,3],
                old_sources='immutable frozen Job2946 eigenstates',scope='complete lowering action for the frozen saved source set; finite-N identity and high phi-phi OPE',
                strict_CFT_certification=False)
    out=a.root/'receipts'/f'production-preflight-{a.job_id}.json'
    out.write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps(record))

if __name__=='__main__':
    main()
