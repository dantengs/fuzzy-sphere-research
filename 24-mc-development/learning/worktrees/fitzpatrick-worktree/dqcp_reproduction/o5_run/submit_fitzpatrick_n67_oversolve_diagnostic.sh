#!/usr/bin/env bash
# Held, fail-closed submission for the isolated N6/N7 00m oversolve diagnostic.
# Usage: dry-run|submit SNAPSHOT OVERSOLVE_OPERATIONS LABEL [--format=json]
set -Eeuo pipefail
[[ $# == 4 || $# == 5 ]] || exit 2
action=$1; snapshot=$(realpath -e -- "$2"); operations=$(realpath -e -- "$3"); label=$4
format=text; [[ $# == 4 ]] || { [[ "$5" == --format=json ]] || exit 2; format=json; }
[[ "$action" == dry-run || "$action" == submit ]] || exit 2
shared=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829
parent="$shared/results/fitzpatrick_continuation_20260904"
control="$parent/n67over_${label}_control"
worker="$operations/fitzpatrick_n67_oversolve_diagnostic.slurm.sh"
checker="$operations/check_fitzpatrick_n67_oversolve_shard.py"
manifest="$operations/n67_oversolve_diagnostic_operations.sha256"
[[ "$snapshot" == "$shared/versions/fitz_f7e1013" && "$(dirname -- "$operations")" == "$shared/versions" ]]
[[ "${operations##*/}" =~ ^fitz_f7e1013_n67over_[0-9a-f]{16}$ ]]
[[ "$label" =~ ^[a-z0-9][a-z0-9._-]{5,48}$ ]]
[[ -f "$worker" && -f "$checker" && -f "$manifest" ]]
(cd -- "$operations" && sha256sum --strict -c "${manifest##*/}") > /dev/null

allowed_nodes=(example-node-384-1 example-node-384-2 example-node-384-3)
node_for() { local slot=$1; printf '%s' "${allowed_nodes[$((slot % ${#allowed_nodes[@]}))]}"; }
solve_specs=("6 24 112" "7 24 112" "6 24 128" "7 24 128" "6 48 112" "7 48 112" "6 48 128" "7 48 128")

plan() { python3 - "$snapshot" "$operations" "$parent" "$control" "$label" <<'PY'
import json,sys
snapshot,ops,parent,control,label=sys.argv[1:]
allowed_nodes=('example-node-384-1','example-node-384-2','example-node-384-3')
jobs=[]; solves={}; solve_slot=0
solve_specs=((6,24,112),(7,24,112),(6,24,128),(7,24,128),
             (6,48,112),(7,48,112),(6,48,128),(7,48,128))
for nm,cores,states in solve_specs:
    ident=f"n{nm}-00m-c{cores}-s{states}"
    root=f"{parent}/n67over_{label}_n{nm}_00m_c{cores}_s{states}"
    node=allowed_nodes[solve_slot % len(allowed_nodes)]
    jobs.append({"id":ident,"role":"00m-oversolve-diagnostic","nm":nm,
        "sector":"00m","cores":cores,"anchor_nstates":states,"root":root,
        "memory_mib":32768,"time_limit_seconds":3600,"exclusive":True,
        "threads_per_core":1,"num_nodes":1,"num_tasks":1,
        "partition":"short","node":node,"writer_lane":f"lane-{solve_slot % len(allowed_nodes)+1}",
        "depends_on":[],
        "diagnostic_only":True,"physical_accepted":False,"optimization_approved":False})
    solves[nm,cores,states]=jobs[-1]
    solve_slot+=1
comparisons=[]
compare_slot=0
for nm in (6,7):
    for edge,reference,candidate in (
        ('c24s112-c48s112',(24,112),(48,112)),
        ('c24s128-c48s128',(24,128),(48,128)),
        ('c24s112-c24s128',(24,112),(24,128)),
        ('c48s112-c48s128',(48,112),(48,128)),
    ):
        ref,can=solves[(nm,*reference)],solves[(nm,*candidate)]
        ident=f'n{nm}-compare-{edge}'
        root=f'{parent}/n67over_{label}_n{nm}_cmp_{edge}'
        node=allowed_nodes[compare_slot % len(allowed_nodes)]
        jobs.append({'id':ident,'role':'subspace-compare','nm':nm,'edge':edge,
            'reference_id':ref['id'],'candidate_id':can['id'],'reference_root':ref['root'],
            'candidate_root':can['root'],'reference_nstates':reference[1],
            'candidate_nstates':candidate[1],'cores':2,'memory_mib':4096,'root':root,
            'time_limit_seconds':3600,'exclusive':True,'threads_per_core':1,
            'num_nodes':1,'num_tasks':1,'partition':'short','node':node,
            'depends_on':[ref['id'],can['id']],'writer_lane':f'lane-{compare_slot % len(allowed_nodes)+1}',
            'diagnostic_only':True,'physical_accepted':False,'optimization_approved':False})
        comparisons.append(jobs[-1]); compare_slot+=1
index={'id':'diagnostic-index','role':'diagnostic-index','nm':0,'cores':2,'memory_mib':4096,
    'time_limit_seconds':1200,'exclusive':True,'threads_per_core':1,
    'num_nodes':1,'num_tasks':1,'partition':'short','node':allowed_nodes[0],
    'root':f'{parent}/n67over_{label}_index','depends_on':[x['id'] for x in comparisons],
    'writer_lane':'lane-1','diagnostic_only':True,'physical_accepted':False,'optimization_approved':False}
jobs.append(index)
print(json.dumps({"schema":"o5-n67-oversolve-diagnostic/v1","snapshot":snapshot,
  "operations":ops,"label":label,"control":control,"diagnostic_only":True,
  "physical_accepted":False,"optimization_approved":False,
  "allowed_nodes":allowed_nodes,"max_concurrency":3,"lane_max_concurrency":1,
  "max_concurrent_solve_memory_mib":98304,"nfs_writer_lane":"three-exclusive-node-lanes",
  "counts":{"jobs":len(jobs),"solves":8,"comparisons":8,"n6":4,"n7":4},
  "jobs":jobs,"preflight_roots":[control]+[x["root"] for x in jobs],
  "transaction":{"mode":"held","on_failure":"cancel-held-new-jobs"}},sort_keys=True))
PY
}
preflight() { plan | python3 -c 'import json,os,sys; p=json.load(sys.stdin); nodes=["example-node-384-1","example-node-384-2","example-node-384-3"]; lanes=dict(zip(nodes,["lane-1","lane-2","lane-3"])); solves=[x for x in p["jobs"] if x["role"]=="00m-oversolve-diagnostic"]; comparisons=[x for x in p["jobs"] if x["role"]=="subspace-compare"]; assert len(p["jobs"])==17 and p["counts"]=={"jobs":17,"solves":8,"comparisons":8,"n6":4,"n7":4}; assert p["allowed_nodes"]==nodes and p["max_concurrency"]==3 and p["lane_max_concurrency"]==1 and p["max_concurrent_solve_memory_mib"]==98304 and p["nfs_writer_lane"]=="three-exclusive-node-lanes"; assert len(solves)==8 and all(not x["depends_on"] for x in solves) and {x["nm"] for x in solves}=={6,7}; assert len(comparisons)==8 and all(len(x["depends_on"])==2 for x in comparisons); assert len(p["preflight_roots"])==18 and len(set(p["preflight_roots"]))==18 and all(x["node"] in nodes and x["writer_lane"]==lanes[x["node"]] for x in p["jobs"]); [(_ for _ in ()).throw(AssertionError(x)) for x in p["preflight_roots"] if os.path.lexists(x)]'; }
if [[ "$action" == dry-run ]]; then
  preflight
  [[ "$format" == json ]] && plan || echo 'jobs=17 solves=8 comparisons=8 n6=4 n7=4 max_concurrency=3 allowed_nodes=example-node-384-1,example-node-384-2,example-node-384-3 nfs_writer_lane=three-exclusive-node-lanes diagnostic_only=true physical_accepted=false optimization_approved=false'
  exit 0
fi

preflight
while IFS= read -r job; do [[ -z "$job" || "$job" != o5n67over-* ]] || exit 1; done <<<"$(squeue -u "$USER" -r -h -o '%j')"
solve_slot=0
for spec in "${solve_specs[@]}"; do
  read -r nm cores states <<<"$spec"
  node=$(node_for "$solve_slot"); solve_slot=$((solve_slot+1))
  sbatch --test-only -p short -w "$node" -N1 -n1 -c"$cores" --threads-per-core=1 --exclusive --mem=32G -t1:00:00 \
    "$worker" "$snapshot" "$operations" "$parent/n67over_${label}_n${nm}_00m_c${cores}_s${states}" "$nm" "$cores" "$states"
done
compare_slot=0
for nm in 6 7; do
  for edge in c24s112-c48s112 c24s128-c48s128 c24s112-c24s128 c48s112-c48s128; do
    case "$edge" in
      c24s112-c48s112) ref=24-112; cand=48-112;; c24s128-c48s128) ref=24-128; cand=48-128;;
      c24s112-c24s128) ref=24-112; cand=24-128;; c48s112-c48s128) ref=48-112; cand=48-128;;
    esac
    node=$(node_for "$compare_slot"); compare_slot=$((compare_slot+1))
    sbatch --test-only -p short -w "$node" -N1 -n1 -c2 --threads-per-core=1 --exclusive --mem=4G -t1:00:00 \
      "$worker" "$snapshot" "$operations" compare "$parent/n67over_${label}_n${nm}_cmp_${edge}" "$nm" "$edge" "$parent/n67over_${label}_n${nm}_00m_c${ref%-*}_s${ref#*-}" "${ref#*-}" "$parent/n67over_${label}_n${nm}_00m_c${cand%-*}_s${cand#*-}" "${cand#*-}"
  done
done
sbatch --test-only -p short -w example-node-384-1 -N1 -n1 -c2 --threads-per-core=1 --exclusive --mem=4G -t0:20:00 \
  "$worker" "$snapshot" "$operations" index "$parent/n67over_${label}_index" "$control"

mkdir -- "$control"; mkdir -- "$control/logs"; plan > "$control/plan.json"; cp -- "$control/plan.json" "$control/approved_plan.json"
printf 'job_id\tplan_id\trole\tnm\tcores\tedge\tdependency\n' > "$control/submission.tsv"
ids=(); role=bootstrap; plan_id=bootstrap; pending_job_name=
failure() {
  local rc=${1:-$?}
  trap - ERR EXIT
  { printf 'state=submission_incomplete\nexit_code=%s\nfailed_role=%s\nfailed_plan_id=%s\nsubmitted_job_ids=%s\npending_job_name=%s\ndiagnostic_only=true\nphysical_accepted=false\noptimization_approved=false\n' "$rc" "$role" "$plan_id" "${ids[*]:-}" "${pending_job_name:--}"; date -u +failed_utc=%Y-%m-%dT%H:%M:%SZ; } > "$control/submission_failure.receipt"
  [[ -z "$pending_job_name" ]] || scancel --user="$USER" --name="$pending_job_name" || true
  [[ ${#ids[@]} == 0 ]] || scancel "${ids[@]}" || true
  exit "$rc"
}
trap failure ERR
put() {
  role=$1; plan_id=$2; shift 2
  local raw submit_rc
  pending_job_name="o5n67over-${label}-${plan_id}"
  if raw=$(sbatch --parsable --hold --no-requeue \
      --job-name="$pending_job_name" --output="$control/logs/%x_%j.out" \
      --error="$control/logs/%x_%j.err" "$@"); then
    id=${raw%%;*}
    [[ "$id" =~ ^[0-9]+$ ]] || failure 65
    ids+=("$id")
    pending_job_name=
  else
    submit_rc=$?
    failure "$submit_rc"
  fi
}
declare -A solve_ids
solve_slot=0
for spec in "${solve_specs[@]}"; do
  read -r nm cores states <<<"$spec"
  plan_id="n${nm}-00m-c${cores}-s${states}"; role=00m-oversolve-diagnostic
  root="$parent/n67over_${label}_n${nm}_00m_c${cores}_s${states}"
  node=$(node_for "$solve_slot"); solve_slot=$((solve_slot+1))
  put "$role" "$plan_id" -p short -w "$node" -N1 -n1 -c"$cores" \
    --threads-per-core=1 --exclusive --mem=32G -t1:00:00 \
    "$worker" "$snapshot" "$operations" "$root" "$nm" "$cores" "$states"
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$id" "$plan_id" "$role" "$nm" "$cores" - - >> "$control/submission.tsv"
  solve_ids["$nm-$cores-$states"]=$id
done
compare_slot=0
for nm in 6 7; do
  for edge in c24s112-c48s112 c24s128-c48s128 c24s112-c24s128 c48s112-c48s128; do
    case "$edge" in
      c24s112-c48s112) ref=24-112; cand=48-112;; c24s128-c48s128) ref=24-128; cand=48-128;;
      c24s112-c24s128) ref=24-112; cand=24-128;; c48s112-c48s128) ref=48-112; cand=48-128;;
    esac
    plan_id="n${nm}-compare-${edge}"; role=subspace-compare
    root="$parent/n67over_${label}_n${nm}_cmp_${edge}"
    ref_id=${solve_ids["$nm-$ref"]}; cand_id=${solve_ids["$nm-$cand"]}
    dependency="--dependency=afterok:${ref_id}:${cand_id}"
    node=$(node_for "$compare_slot"); compare_slot=$((compare_slot+1))
    put "$role" "$plan_id" -p short -w "$node" -N1 -n1 -c2 --threads-per-core=1 --exclusive --mem=4G -t1:00:00 $dependency "$worker" "$snapshot" "$operations" compare "$root" "$nm" "$edge" "$parent/n67over_${label}_n${nm}_00m_c${ref%-*}_s${ref#*-}" "${ref#*-}" "$parent/n67over_${label}_n${nm}_00m_c${cand%-*}_s${cand#*-}" "${cand#*-}"
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$id" "$plan_id" "$role" "$nm" 2 "$edge" "$ref_id,$cand_id" >> "$control/submission.tsv"
  done
done
plan_id=diagnostic-index; role=diagnostic-index; root="$parent/n67over_${label}_index"
comparison_ids=("${ids[@]:8}")
dependency="--dependency=afterok:$(IFS=:; echo "${comparison_ids[*]}")"
put "$role" "$plan_id" -p short -w "${allowed_nodes[0]}" -N1 -n1 -c2 --threads-per-core=1 --exclusive --mem=4G -t0:20:00 $dependency "$worker" "$snapshot" "$operations" index "$root" "$control"
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$id" "$plan_id" "$role" 0 2 - "${comparison_ids[*]}" >> "$control/submission.tsv"
[[ ${#ids[@]} == 17 ]]
for id in "${ids[@]}"; do scontrol show job -o "$id"; done > "$control/submitted_jobs.scontrol"
python3 - "$control/plan.json" "$control/submission.tsv" "$control/submitted_jobs.scontrol" "$control/held_verification.json" <<'PY'
import csv,json,pathlib,re,sys
plan_path,table_path,scontrol_path,out=map(pathlib.Path,sys.argv[1:])
plan=json.loads(plan_path.read_text(encoding="utf-8")); jobs=plan["jobs"]
allowed_nodes=["example-node-384-1","example-node-384-2","example-node-384-3"]
lanes=dict(zip(allowed_nodes,["lane-1","lane-2","lane-3"]))
assert plan["allowed_nodes"]==allowed_nodes and plan["max_concurrency"]==3
assert plan["lane_max_concurrency"]==1 and plan["max_concurrent_solve_memory_mib"]==98304
assert plan["nfs_writer_lane"]=="three-exclusive-node-lanes"
solves=[job for job in jobs if job["role"]=="00m-oversolve-diagnostic"]
comparisons=[job for job in jobs if job["role"]=="subspace-compare"]
assert len(solves)==8 and all(not job["depends_on"] for job in solves)
assert {job["nm"] for job in solves[:3]}=={6,7}
assert len(comparisons)==8
for job in comparisons:
    assert job["depends_on"]==[job["reference_id"],job["candidate_id"]]
assert jobs[-1]["role"]=="diagnostic-index" and jobs[-1]["depends_on"]==[job["id"] for job in comparisons]
assert all(job["node"] in allowed_nodes and job["writer_lane"]==lanes[job["node"]] and job["exclusive"] for job in jobs)
with table_path.open(encoding="utf-8",newline="") as f: rows=list(csv.DictReader(f,delimiter="\t"))
assert len(jobs)==len(rows)==17 and len({r["job_id"] for r in rows})==17
mapping={r["plan_id"]:r["job_id"] for r in rows}; assert set(mapping)=={j["id"] for j in jobs}
lines=scontrol_path.read_text(encoding="utf-8").splitlines(); assert len(lines)==17
byid={re.search(r"(?:^| )JobId=(\d+)",line).group(1):line for line in lines}; assert set(byid)==set(mapping.values())
def field(line,key):
    match=re.search(rf"(?:^| ){re.escape(key)}=([^ ]+)",line)
    assert match,key
    return match.group(1)
def memory_mib(value):
    match=re.fullmatch(r"(\d+)([KMGTP]?)",value); assert match,value
    amount=int(match.group(1)); unit=match.group(2)
    factors={'':1,'K':1024,'M':1024**2,'G':1024**3,'T':1024**4,'P':1024**5}
    result_bytes=amount*factors[unit]; assert result_bytes % (1024**2)==0,value
    return result_bytes//(1024**2)
def duration_seconds(value):
    match=re.fullmatch(r"(?:(\d+)-)?(\d+):(\d+):(\d+)",value); assert match,value
    days,hours,minutes,seconds=match.groups()
    return int(days or 0)*86400+int(hours)*3600+int(minutes)*60+int(seconds)
for job in jobs:
    line=byid[mapping[job["id"]]]
    assert "JobState=PENDING" in line and "JobHeldUser" in line and "example-node-384-4" not in line
    assert field(line,"Requeue")=="0"
    assert f'JobName=o5n67over-{plan["label"]}-{job["id"]}' in line
    assert re.search(rf"(?:^| )CPUs/Task={job['cores']}(?: |$)",line)
    assert re.search(rf"ReqTRES=[^ ]*cpu={job['cores']}(?:,| )",line)
    assert int(field(line,"NumTasks"))==job["num_tasks"]
    assert field(line,"NumNodes") in (str(job["num_nodes"]),f'{job["num_nodes"]}-{job["num_nodes"]}')
    assert memory_mib(field(line,"MinMemoryNode"))==job["memory_mib"]
    assert duration_seconds(field(line,"TimeLimit"))==job["time_limit_seconds"]
    assert field(line,"Exclusive")=="NODE" and field(line,"ReqB:S:C:T")=="0:0:*:1"
    assert job["exclusive"] is True and job["threads_per_core"]==1
    assert field(line,"Partition")==job["partition"] and field(line,"ReqNodeList")==job["node"]
    assert "ArrayJobId=" not in line and "ArrayTaskId=" not in line
    expected_dependencies=[mapping[dep] for dep in job["depends_on"]]
    raw_dependency=field(line,"Dependency")
    if not expected_dependencies:
        assert raw_dependency=="(null)"
    else:
        actual_dependencies=[]
        for item in raw_dependency.split(','):
            match=re.fullmatch(r"afterok:([0-9:]+)(?:\(unfulfilled\))?",item)
            assert match,item
            actual_dependencies.extend(match.group(1).split(':'))
        assert len(actual_dependencies)==len(set(actual_dependencies))
        assert set(actual_dependencies)==set(expected_dependencies)
assert len([x for x in jobs if x["role"]=="subspace-compare"])==8
assert jobs[-1]["role"]=="diagnostic-index"
out.write_text(json.dumps({"schema":1,"held_transaction_verified":True,"job_count":17,"comparison_count":8,
    "allowed_nodes":allowed_nodes,"max_concurrency":3,"lane_max_concurrency":1,
    "max_concurrent_solve_memory_mib":98304,
    "diagnostic_only":True,"physical_accepted":False,"optimization_approved":False,
    "job_ids":[r["job_id"] for r in rows]},sort_keys=True,indent=2)+"\n",encoding="utf-8")
PY
printf 'state=held-verified\njob_count=17\ncomparison_count=8\ndiagnostic_only=true\nphysical_accepted=false\noptimization_approved=false\n' > "$control/wave.meta"
sha256sum "$control/submission.tsv" "$control/plan.json" "$control/approved_plan.json" "$control/submitted_jobs.scontrol" "$control/held_verification.json" "$control/wave.meta" > "$control/control.sha256"
scontrol release "$(IFS=,; echo "${ids[*]}")"
trap - ERR
