"""Submit only the authorized Stage B jobs; durable receipt prevents duplicates."""
import datetime,fcntl,json,os,pathlib,subprocess
root=pathlib.Path('/nfs/work/researcher/Tcc_XY_Missing_20261017')
lock=(root/'submit_stageB.lock').open('a')
fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
p=root/'stageB_submission_receipt.json'
r=json.loads(p.read_text()) if p.exists() else dict(submitted_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),base_commit='232da369f399e6ec09574dc5f1a67df1e6352a6a',remote_root=str(root),jobs={})
def save():
    t=p.with_suffix('.partial')
    with t.open('w') as f:
        json.dump(r,f,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
    os.replace(t,p)
for name in ('stageB_N5','stageB_N6_9','stageB_N10_11','stageB_int11_N6_7'):
    if name in r['jobs']:continue
    cmd=['sbatch','--parsable']
    if name!='stageB_N5':cmd+=['--dependency=afterok:'+r['jobs']['stageB_N5']['job_id']]
    script=root/'jobs'/(name+'.sbatch');cmd.append(str(script))
    out=subprocess.check_output(cmd,text=True).strip();job=out.split(';')[0]
    assert job.isdigit(),out
    r['jobs'][name]=dict(job_id=job,script=str(script),command=cmd)
    save()
print(json.dumps(r,indent=2))
