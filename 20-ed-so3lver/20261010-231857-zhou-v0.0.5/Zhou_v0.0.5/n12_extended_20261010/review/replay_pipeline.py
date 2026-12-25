"""Replay frozen Python acceptance against existing actual Julia exports.

Only reviewer-owned copies/results are written; Julia and old inputs are untouched.
"""
import hashlib
import json
import os
import shutil
import subprocess
import sys
import uuid
from pathlib import Path

ROOT=Path(__file__).resolve().parent.parent
OLD=ROOT.parent/'n12_gstar_20261008'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def run(cmd,log):
    p=subprocess.run([sys.executable,*map(str,cmd)],capture_output=True,text=True,encoding='utf-8',errors='replace')
    log.write_text(p.stdout+'\n'+p.stderr,encoding='utf-8')
    if p.returncode:raise RuntimeError(f'{cmd[0]} failed; inspect {log}')

def main():
    os.environ.pop('EXT_OPE_VERIFICATION_NAME',None)
    work=ROOT/'review'/('replay_'+uuid.uuid4().hex[:10]);work.mkdir()
    hashes={name:sha(ROOT/name) for name in ('primary/primary_analysis.py','ope/extended_ope.jl','ope/verify_extended.py')}
    records=[]
    for n in (4,6):
        export=work/f'N{n}_extended'
        shutil.copytree(ROOT/f'ope/tests/N{n}',export,
            ignore=lambda folder,names:[name for name in names if name.startswith('independent_verification')])
        source=OLD/f'code/spectrum_tests/N{n}_final'
        post=OLD/f'code/post_tests/N{n}_final_v2_post'
        run([ROOT/'ope/verify_extended.py',export,source,post,'--allow-low-n'],work/f'N{n}_verify.log')
        output=work/f'N{n}_primary'
        run([ROOT/'primary/primary_analysis.py','--post',post,'--current',OLD/f'code/post_tests/N{n}_final_v2_current',
             '--audit',OLD/f'code/post_tests/audit_n{n}_complete.json','--extended',export,'--require-extended',
             '--output',output,'--N',n,'--g','.95','--lowN-test'],work/f'N{n}_primary.log')
        scalar=work/f'N{n}_scalar.json'
        run([ROOT/'review/replay_scalar_evidence.py','--post',post,'--extended',export,'--primary',output,
             '--output',scalar],work/f'N{n}_scalar.log')
        proof=json.loads((export/'independent_verification.json').read_text())
        primary=json.loads((output/'summary.json').read_text())
        records.append(dict(N=n,proof=proof,primary_summary_sha256=sha(output/'summary.json'),
                            primary_status=primary['status'],scalar_replay=str(scalar)))
    assert all(sha(ROOT/name)==h for name,h in hashes.items()),'Source changed during reviewer replay'
    report=dict(status='PASS',scope='actual N4/N6 export replay, no repeated Julia run and no N12 new-result claim',
                source_sha256=hashes,work=str(work),results=records)
    receipt=ROOT/'review/final_pipeline_replay.json'
    receipt.write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(dict(status='PASS',source_sha256=hashes,work=str(work))))

if __name__=='__main__':main()
