"""Codex scheduling wrapper. Archive each return value before the Gemini report is formatted."""
import json,time,hashlib
from pathlib import Path
import ablation_2pts_and_free_omega_gls as audit
original_worker=audit._worker
def archived_worker(job):
    task_id, ds_name, df, dphi, ds=job
    h=hashlib.sha256(df.to_csv(index=False).encode()+repr((dphi,ds)).encode()+b''.join(Path(s).read_bytes() for s in ['ablation_2pts_and_free_omega_gls.py','phase1_incremental_fixes.py','phase2_bootstrap_vs_slowflow_and_singlet.py'])).hexdigest()[:16]
    f=Path("ablation_jobs")/f'{task_id}_{ds_name}_{h}.json'
    if f.exists():
        return (task_id, ds_name, json.loads(f.read_text(encoding="utf8")))
    t=time.perf_counter()
    r=original_worker(job)
    f.write_text(json.dumps(r[2],ensure_ascii=False,indent=2,default=lambda x:x.item()),encoding="utf8")
    print(task_id,ds_name,round(time.perf_counter()-t,2),flush=True)
    return r
if __name__=="__main__":
    Path("ablation_jobs").mkdir(exist_ok=True)
    audit._worker=archived_worker
    audit.os.cpu_count=lambda:10
    audit.main()



