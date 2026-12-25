"""Real pinned launchers plus synthetic workers only; no scientific code exported."""
import argparse
import json
import os
from pathlib import Path
import sys
import time
import freeze_bundle
import node_preflight

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mc-repo')
    parser.add_argument('--mc-commit')
    parser.add_argument('--ed-repo')
    parser.add_argument('--ed-commit')
    parser.add_argument('--fixture',type=Path)
    parser.add_argument('--export-only',action='store_true')
    args=parser.parse_args()
    folder=Path(__file__).parent/('launcher-test-'+str(time.time_ns()));folder.mkdir()
    if args.fixture:
        provenance=json.loads((args.fixture/'SOURCE.json').read_text())
        data={name:(args.fixture/name).read_bytes() for name in ('supervisor.py','sealed.py')}
        if any(freeze_bundle.sha(raw)!=provenance['hashes'][name] for name,raw in data.items()):raise ValueError('fixture hash mismatch')
    else:
        data={
            'supervisor.py':freeze_bundle.blob(args.mc_repo,args.mc_commit,'experiments/ising_af_gk/supervisor.py'),
            'sealed.py':freeze_bundle.blob(args.ed_repo,args.ed_commit,'experiments/ising_af_gk_reference/sealed.py')}
        provenance={'mc_commit':args.mc_commit,'ed_commit':args.ed_commit,'hashes':{n:freeze_bundle.sha(b) for n,b in data.items()}}
    for name,raw in data.items():(folder/name).write_bytes(raw)
    (folder/'SOURCE.json').write_text(json.dumps(provenance,indent=2))
    if args.export_only:
        print(json.dumps({'process':'synthetic-fixture-exported','fixture':str(folder)}));return
    if os.name!='posix':raise RuntimeError('Linux synthetic process test required')
    # Synthetic environment only; these tests do not represent a real Slurm job.
    os.environ['SLURM_JOB_ID']='900001'
    for name in ('SLURM_ARRAY_TASK_ID','SLURM_ARRAY_JOB_ID'):os.environ.pop(name,None)
    node_preflight.PYTHON=sys.executable
    observations={
        'mc':node_preflight.dummy(folder/'mc',folder/'supervisor.py',None),
        'ed':node_preflight.dummy(folder/'ed',folder/'supervisor.py',folder/'sealed.py'),
        'rejection':node_preflight.dummy(folder/'rejection',folder/'supervisor.py',None,True)}
    report={'kind':'infrastructure_only','synthetic_only':True,'source_hashes':{n:freeze_bundle.sha(b) for n,b in data.items()},
            'mc_commit':provenance['mc_commit'],'ed_commit':provenance['ed_commit'],'observations':observations}
    target=folder/'REPORT.json';target.write_text(json.dumps(report,indent=2))
    print(json.dumps({'process':'synthetic-integration-passed','report':str(target)}))

if __name__=='__main__':main()
