"""Prepare local review scripts only. No SSH/upload/sbatch call is made."""
from pathlib import Path
import hashlib,json,shutil
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'fullq_job_review_v2';OUT.mkdir(exist_ok=True)
receipt=json.loads((ROOT/'metadata_receipt.json').read_text(encoding='utf-8'))['sha256']
parity_sha=receipt['parity_20261013/N12/parity_kk.csv']
summary_sha=receipt['parity_20261013/N12/parity_summary.toml']
config_sha=receipt['supp_v0116_20261012/N12/coverage_run.toml']
shutil.copy2(ROOT/'fullq_job/xy_full_sources_sectors.jl',OUT/'xy_full_sources_sectors.jl')
shutil.copy2(ROOT/'fullq_job/check_source_tree.jl',OUT/'check_source_tree.jl')

preflight='''from pathlib import Path
import argparse,csv,hashlib,re,json
EXPECTED_RUN='/nfs/work/researcher/Tcc_v0.0.1_20261011/results/supp_v0116_20261012/N12'
EXPECTED_PARITY='@PARITY@'
EXPECTED_CONFIG='@CONFIG@'
EXPECTED_SUMMARY='@SUMMARY@'
def check(run,config,parity,summary):
    assert run.rstrip('/')==EXPECTED_RUN,'input run must be 3889, never shadow'
    for path,want in [(config,EXPECTED_CONFIG),(parity,EXPECTED_PARITY),(summary,EXPECTED_SUMMARY)]:
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==want,'input SHA mismatch: '+str(path)
    text=Path(summary).read_text(encoding='utf-8')
    hit=re.search(r'^run\\s*=\\s*"([^\"]+)"',text,re.M)
    assert hit and hit.group(1).rstrip('/')==EXPECTED_RUN,'parity summary is not for 3889'
    expected={(0,b,l) for b in (0,1,2) for l in range(4)}
    actual=set();keys=set();count=0;total=0
    with Path(parity).open(encoding='utf-8',newline='') as f:
        for row in csv.DictReader(f):
            total+=1
            if abs(float(row['threshold'])-.25)>1e-12:continue
            a,b,l=[int(round(float(row[k]))) for k in ('sA','sB','L')]
            assert all(abs(float(row[k])-v)<1e-12 for k,v in [('sA',a),('sB',b),('L',l)]),'noninteger sector in parity_kk'
            key=(a,b,l,int(round(float(row['C2']))),int(round(float(row['mode']))))
            assert key not in keys,'duplicate parity mode'
            keys.add(key);actual.add((a,b,l));count+=1
    assert actual==expected,'12/12 coverage failed: missing='+str(sorted(expected-actual))+' extra='+str(sorted(actual-expected))
    assert total==411 and count==109,'unexpected parity mode count'
    result={'run':run,'coverage':'12/12','parity_job':3675,'all_threshold_parity_rows':total,'threshold025_modes':count,'reuse_parity':True}
    print(json.dumps(result));return result
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--run',required=True);p.add_argument('--config',required=True);p.add_argument('--parity',required=True);p.add_argument('--summary',required=True)
    a=p.parse_args();check(a.run,a.config,a.parity,a.summary)
'''.replace('@PARITY@',parity_sha).replace('@CONFIG@',config_sha).replace('@SUMMARY@',summary_sha)
(OUT/'check_inputs.py').write_text(preflight,encoding='utf-8',newline='\n')

blocked='''#!/bin/bash
set -euo pipefail
# Read allocated nodes of the protected projects, never execute a job name.
squeue -h --states=RUNNING,COMPLETING,CONFIGURING,SUSPENDED -o '%j|%N' |
while IFS='|' read -r name nodes; do
    case "$name" in
        *SO5G44*|*SimBootJob*)
            test -n "$nodes" || { echo 'Cannot resolve protected-project nodes' >&2; exit 1; }
            scontrol show hostnames "$nodes"
            ;;
    esac
done | sort -u
'''
(OUT/'list_blocked_nodes.sh').write_text(blocked,encoding='utf-8',newline='\n')
nodeguard='''#!/bin/bash
set -euo pipefail
P=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
blocked=$(bash "$P/list_blocked_nodes.sh")
node=${SLURMD_NODENAME:-$(hostname -s)}
if printf '%s\\n' "$blocked" | grep -Fxq -- "$node"; then
    echo "FAIL_PROTECTED_PROJECT_ON_NODE $node" >&2
    exit 1
fi
echo "NODE_GUARD_PASS $node"
'''
(OUT/'check_node_is_clear.sh').write_text(nodeguard,encoding='utf-8',newline='\n')

job=(ROOT/'fullq_job/fullq_mainchain.sbatch').read_text(encoding='utf-8')
job=job.replace('review/n12_mainchain_blind_20261028','review/n12_mainchain_fullq_review_20261028')
needle='exec 9>"$P/fullq.writer.lock"'
assert job.count(needle)==1
job=job.replace(needle,'''python3 -B "$P/check_inputs.py" --run "$R" --config "$R/coverage_run.toml" \\
 --parity "$PARITY" --summary "$B/results/parity_20261013/N12/parity_summary.toml"
bash "$P/check_node_is_clear.sh"
'''+needle)
(OUT/'fullq_mainchain.sbatch').write_text(job,encoding='utf-8',newline='\n')

submit='''#!/bin/bash
# Review/plan is the default. Use submit only after explicit human authorization.
set -euo pipefail
mode=${1:-plan}
case "$mode" in plan|submit) ;; *) echo 'usage: submit_fullq.sh [plan|submit]' >&2; exit 2;; esac
P=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
R=$B/results/supp_v0116_20261012/N12
PARITY=$B/results/parity_20261013/N12/parity_kk.csv
python3 -B "$P/check_inputs.py" --run "$R" --config "$R/coverage_run.toml" \\
 --parity "$PARITY" --summary "$B/results/parity_20261013/N12/parity_summary.toml"
blocked=$(bash "$P/list_blocked_nodes.sh" | paste -sd, -)
args=()
test -z "$blocked" || args+=("--exclude=$blocked")
printf 'PROTECTED_PROJECT_EXCLUDE=%s\\n' "${blocked:-none}"
printf 'RESOURCE_PLAN cpus=64 mem=350G wall_limit=12h parity=reuse3675 coverage=12/12\\n'
if [ "$mode" = plan ]; then
    echo 'PLAN_ONLY: no sbatch call and no output-directory creation'
    exit 0
fi
exec 9>"$P/submission.lock"
flock -n 9 || { echo FAIL_CONCURRENT_SUBMIT >&2; exit 1; }
active=$(squeue -h -u "$(id -un)" -n N12_main_fullQ -o '%i')
test -z "$active" || { echo "FAIL_ACTIVE_JOB $active" >&2; exit 1; }
test ! -e "$B/results/fullQ_mainchain_20261028/N12" || { echo FAIL_NEW_OUTPUT_REQUIRED >&2; exit 1; }
sbatch --parsable "${args[@]}" "$P/fullq_mainchain.sbatch"
'''
(OUT/'submit_fullq.sh').write_text(submit,encoding='utf-8',newline='\n')
record={'status':'local_review_only_not_uploaded_not_submitted','execution_authorized':False,
 'source_run':'/nfs/work/researcher/Tcc_v0.0.1_20261011/results/supp_v0116_20261012/N12',
 'reuse_parity_job':3675,'required_sector_coverage':'12/12',
 'output':'/nfs/work/researcher/Tcc_v0.0.1_20261011/results/fullQ_mainchain_20261028/N12',
 'protected_job_prefixes':['SO5G44','SimBootJob'],'node_policy':'dynamic --exclude at authorized submission; fail at job start if protected project is present',
 'resources':{'physical_CPUs':64,'memory':'350G','wall_limit_hours':12},
 'sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in OUT.iterdir() if p.is_file() and p.name!='REVIEW_ONLY.json'}}
(OUT/'REVIEW_ONLY.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
print('Prepared revised review-only fullQ scripts; no cluster actions')
