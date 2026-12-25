"""Submit exclusive DQCP sectors; no files or previous jobs are removed."""
import argparse,json,subprocess
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('code');p.add_argument('output');p.add_argument('N',type=int,choices=(8,9,10));p.add_argument('--dry-run',action='store_true');a=p.parse_args()
cpus,mem,coupling={8:(16,'64G','-0.8904'),9:(64,'256G','-0.915'),10:(256,'0','-0.9437')}[a.N]
out=Path(a.output);jobs={}
if not a.dry_run:out.mkdir(parents=True,exist_ok=False)
record={'N':a.N,'V0':float(coupling),'cpus_per_sector':cpus,'memory':mem,'exclusive':True,'schedule':'initial-window-analysis','jobs':jobs}
def submit(stage,dependency=None):
    args=['sbatch','--parsable','--exclusive',f'--cpus-per-task={cpus}',f'--mem={mem}',f'--job-name=a020-n{a.N}-{stage}',f'--output={out}/slurm-{stage}-%j.out']
    if a.N==10:args+=['--constraint=epyc9755']
    if dependency:args+=['--dependency='+dependency]
    args +=[str(Path(a.code)/'cluster/dqcp_sector_dag.sbatch'),a.code,str(out),stage,str(a.N),coupling]
    if a.dry_run:
        print(json.dumps(args));job=str(9000+len(jobs))
    else:job=subprocess.check_output(args,text=True).strip().split(';')[0]
    jobs[stage]=job
    if not a.dry_run:(out/'submission.json').write_text(json.dumps(record,indent=2))
    return job
basis=submit('basis')
sectors=('scalar','stress','descendant','vector')
for sector in sectors:submit(sector+'_initial','afterok:'+basis)
# A window needs its own cached spectrum and the two energy anchors only.
for sector in sectors:
    required=dict.fromkeys(('scalar','stress',sector))
    submit(sector+'_window','afterok:'+':'.join(jobs[s+'_initial'] for s in required))
submit('analysis','afterok:'+':'.join(jobs[s+'_window'] for s in sectors))
print(json.dumps(record))
