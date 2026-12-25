#!/usr/bin/env bash
# Full N6->N7 benchmark DAG: held transaction, one serial NFS writer lane.
set -Eeuo pipefail
[[ $# == 4 || $# == 5 ]] || exit 2
action=$1; snapshot=$(realpath -e -- "$2"); ops=$(realpath -e -- "$3"); label=$4
fmt=text; [[ $# == 4 ]] || { [[ "$5" == --format=json ]] || exit 2; fmt=json; }
[[ "$action" == dry-run || "$action" == preflight || "$action" == submit ]] || exit 2
shared=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829
parent="$shared/results/fitzpatrick_continuation_20260904"; prefix="n67opt_$label"; control="$parent/${prefix}_control"
case="$ops/fitzpatrick_n67_benchmark.slurm.sh"; merge="$ops/fitzpatrick_n67_merge.slurm.sh"
gate="$ops/fitzpatrick_n67_gate.slurm.sh"; resource="$ops/check_fitzpatrick_n67_resources.py"
subspace="$ops/compare_fitzpatrick_n67_cache_subspaces.jl"; point="$ops/check_fitzpatrick_n67_point.py"
[[ "$snapshot" == "$shared/versions/fitz_f7e1013" && "$(dirname "$ops")" == "$shared/versions" ]]
[[ "$(basename "$ops")" =~ ^fitz_f7e1013_n67opt_[0-9a-f]{16}$ && "$label" =~ ^[a-z0-9][a-z0-9._-]{5,48}$ ]]
[[ -f "$case" && -f "$merge" && -f "$gate" && -f "$resource" && -f "$subspace" && -f "$point" && -f "$ops/operations.sha256" ]]
(cd "$ops" && sha256sum --strict -c operations.sha256) > /dev/null
R(){ printf '%s/%s_n%s_%s_%s_c%s_r%s' "$parent" "$prefix" "$1" "$2" "$3" "$4" "$5"; }
M(){ printf '%s/%s_n%s_mergedcache' "$parent" "$prefix" "$1"; }
G(){ printf '%s/%s_n%s_%s_gate' "$parent" "$prefix" "$1" "$2"; }
F(){ printf '%s/%s_final_gate' "$parent" "$prefix"; }
plan(){ python3 - "$snapshot" "$ops" "$label" "$parent" "$control" <<'PY'
import json,sys
s,o,l,p,ctl=sys.argv[1:]; cs=(24,48,96); tags=("00p","00m","10p","10m","20p","20m","11m"); pre="n67opt_"+l
R=lambda n,a,t,c,r:f"{p}/{pre}_n{n}_{a}_{t}_c{c}_r{r}"; M=lambda n:f"{p}/{pre}_n{n}_mergedcache";G=lambda n,a:f"{p}/{pre}_n{n}_{a}_gate"
J=[];C=[];W=[]
def add(i,role,n,deps,case=False,**kw):
 d=dict(id=i,role=role,nm=n,depends_on=deps,physical_accepted=False,**kw);J.append(d)
 if case:C.append(dict(id=i,role=role,nm=n,sector=d["sector"],cores=d["cores"],repeat=d["repeat"],root=d["root"],deps=deps,physical_accepted=False))
 if role in ("pilot","cold-sector","production-sector","merge"):W.append(i)
 return d
for n in (6,7):
 prior=[W[-1],"n6-matrix-gate"] if n==7 else []
 pi=add(f"n{n}-pilot","pilot",n,prior,True,sector="00m",cores=48,repeat=1,root=R(n,"pilot","00m",48,1),cache=R(n,"pilot","00m",48,1)+"/cache",writer_lane="single-serial")
 rg=add(f"n{n}-resource-gate","resource-gate",n,[pi["id"]],sector="-",cores=2,repeat=0,root=G(n,"resource"),cache="-",writer_lane="control")
 prev=pi["id"]; cold={}
 for c in cs:
  for r in (1,2,3):
   i=f"n{n}-cold-00m-c{c}-r{r}"; cold[c,r]=add(i,"cold-sector",n,[prev,rg["id"]],True,sector="00m",cores=c,repeat=r,root=R(n,"cold","00m",c,r),cache=R(n,"cold","00m",c,r)+"/cache",writer_lane="single-serial");prev=i
 prod={}
 for t in ("00p","10p","10m","20p","20m","11m"):
  i=f"n{n}-production-{t}";prod[t]=add(i,"production-sector",n,[prev],True,sector=t,cores=48,repeat=1,root=R(n,"production",t,48,1),cache=R(n,"production",t,48,1)+"/cache",writer_lane="single-serial");prev=i
 ins=[dict(sector="00m",job_id=cold[48,1]["id"])]+[dict(sector=t,job_id=prod[t]["id"]) for t in prod]
 me=add(f"n{n}-merge","merge",n,[x["job_id"] for x in ins],sector="-",cores=2,repeat=0,root=M(n)+"_merge_control",cache=M(n),inputs=ins,writer_lane="single-serial")
 pts=[]
 for c in cs:
  for r in (1,2,3):
   i=f"n{n}-point-c{c}-r{r}";pts.append(add(i,"point",n,[me["id"]],True,sector="point",cores=c,repeat=r,root=R(n,"point","cacheonly",c,r),cache=M(n),writer_lane="read-only-point"))
 add(f"n{n}-matrix-gate","matrix-gate",n,[x["id"] for x in pts],sector="-",cores=2,repeat=0,root=G(n,"matrix"),cache="-",writer_lane="control")
add("n67-final-gate","final-gate",None,["n6-matrix-gate","n7-matrix-gate"],sector="-",cores=2,repeat=0,root=f"{p}/{pre}_final_gate",cache="-",writer_lane="control")
roots=[x["root"] for x in J]+[ctl,M(6),M(7)]
speed=[]
for n in (6,7):
 speed.append(dict(id=f"n{n}-cold-c48-to-c96",baseline=dict(role="cold-sector",nm=n,sector="00m",cores=48),optimized=dict(role="cold-sector",nm=n,sector="00m",cores=96)))
preregistered=dict(cold_speedup=speed,affinity=dict(status="not_applicable",reason="only one reviewed CPU-binding policy is scheduled; matrix gate checks placement correctness rather than inventing an affinity baseline"))
print(json.dumps(dict(schema="o5-n67-full-matrix-plan/v2",snapshot=s,operations=o,label=l,physical_accepted=False,counts=dict(jobs=57,cases=50),cases=C,jobs=J,pre_registered_gates=preregistered,transactions=dict(mode="held",nfs_writer_lane="single-serial",writer_sequence=W,partial_submission_receipt=ctl+"/submission_failure.receipt",partial_submission=dict(action="cancel-held-new-jobs",required_receipt_fields=["submitted_job_ids","failed_role","state","exit_code","failed_utc"])),manifests=dict(operations_name=o.rsplit("/",1)[-1],operations_manifest="operations.sha256",preflight_roots=roots)),sort_keys=True))
PY
}
preflight(){ plan|python3 -c 'import json,sys; x=json.load(sys.stdin)["manifests"]["preflight_roots"];assert len(x)==60 and len(set(x))==60;[(_ for _ in ()).throw(AssertionError(r)) if __import__("os").path.lexists(r) else None for r in x]'; }
if [[ "$action" == dry-run ]]; then preflight; [[ "$fmt" == json ]]&&plan||echo 'jobs=57 cases=50 preflight_roots=60 nfs_writer_lane=single-serial physical_accepted=false';exit;fi
# No squeue|grep pipeline: prevents pipefail SIGPIPE false failures.
while IFS= read -r j;do [[ -z "$j" || "$j" != o5n67-* ]]||exit 1;done <<<"$(squeue -u "$USER" -r -h -o '%j')"
for n in example-node-384-1 example-node-384-2 example-node-384-3 xeon8474c-512-1;do
  mapfile -t idle_names < <(sinfo -N -h -n "$n" -t idle -o '%N' | sort -u)
  [[ "$n" != example-node-384-4 && ${#idle_names[@]} -eq 1 && "${idle_names[0]}" == "$n" ]] || exit 1
done
preflight
# Validate every allocation tuple before any output root is made.
for c in 24 48 96;do sbatch --test-only -p short -w example-node-384-1 -N1 -n1 -c"$c" --threads-per-core=1 --exclusive --mem=32G -t1:00:00 "$case" "$snapshot" "$ops" "$(R 6 cold 00m "$c" 1)" 6 sector:00m "$c" -;sbatch --test-only -p short -w example-node-384-2,example-node-384-3 -N1 -n1 -c"$c" --threads-per-core=1 --mem=32G -t1:00:00 "$case" "$snapshot" "$ops" "$(R 6 point cacheonly "$c" 1)" 6 point-cache-only "$c" "$(M 6)";done
sbatch --test-only -p short -w xeon8474c-512-1 -N1 -n1 -c2 --threads-per-core=1 --mem=4G -t0:30:00 "$merge" "$snapshot" "$ops" "$(M 6)" 6 00p=x 00m=x 10p=x 10m=x 20p=x 20m=x 11m=x
sbatch --test-only -p short -w xeon8474c-512-1 -N1 -n1 -c2 --threads-per-core=1 --mem=4G -t0:30:00 "$gate" "$snapshot" "$ops" "$(G 6 resource)" "$control" resource-gate 6 "resource_check=$resource"
if [[ "$action" == preflight ]]; then
  echo 'preflight=passed jobs_submitted=0 physical_accepted=false'
  exit 0
fi
mkdir "$control" "$control/logs";plan>"$control/plan.json";cp -- "$control/plan.json" "$control/approved_plan.json";printf 'job_id\trole\tplan_id\n'>"$control/submission.tsv";ids=()
fail(){ q=${1:-$?};trap - ERR EXIT;{ printf 'state=submission_incomplete\nexit_code=%s\nfailed_role=%s\nfailed_plan_id=%s\nsubmitted_job_ids=%s\n' "$q" "${role:-unknown}" "${plan_id:-unknown}" "${ids[*]:-}";date -u +failed_utc=%Y-%m-%dT%H:%M:%SZ;} >"$control/submission_failure.receipt";[[ ${#ids[@]} == 0 ]]||scancel "${ids[@]}"||true;exit "$q";};trap fail ERR
# Submitters are held; full production expansion mirrors the JSON DAG. Each writer
# directly depends on the preceding writer, merges consume exact-seven roots, and
# all N7 ancestors include N6's matrix gate.
put(){ role=$1;plan_id=$2;shift 2
 if id=$(sbatch --parsable --hold --no-requeue \
   --job-name="o5n67-${label}-${plan_id}" --output="$control/logs/%x_%j.out" \
   --error="$control/logs/%x_%j.err" "$@"); then
  ids+=("$id");printf '%s\t%s\t%s\n' "$id" "$role" "$plan_id">>"$control/submission.tsv"
 else
  submit_rc=$?; fail "$submit_rc"
 fi
}
# The reviewed deployment's matrix gate accepts role/control/key-value arguments.
last=;declare -A MG P PR
for n in 6 7;do
 dep=;[[ "$n" == 7 ]]&&dep="--dependency=afterok:$last:${MG[6]}"
 put pilot "n${n}-pilot" -p short -w example-node-384-1 -N1 -n1 -c48 --threads-per-core=1 --exclusive --mem=32G -t1:00:00 $dep "$case" "$snapshot" "$ops" "$(R "$n" pilot 00m 48 1)" "$n" sector:00m 48 - 1;pilot=$id;last=$id
 put resource-gate "n${n}-resource-gate" -p short -w xeon8474c-512-1 -N1 -n1 -c2 --threads-per-core=1 --mem=4G -t0:30:00 --dependency=afterok:$pilot "$gate" "$snapshot" "$ops" "$(G "$n" resource)" "$control" resource-gate "$n" "resource_check=$resource";rg=$id
 for c in 24 48 96;do for r in 1 2 3;do
  put cold-sector "n${n}-cold-00m-c${c}-r${r}" -p short -w example-node-384-1 -N1 -n1 -c"$c" --threads-per-core=1 --exclusive --mem=32G -t1:00:00 --dependency=afterok:$last:$rg "$case" "$snapshot" "$ops" "$(R "$n" cold 00m "$c" "$r")" "$n" sector:00m "$c" - "$r";last=$id;[[ "$c,$r" == 48,1 ]]&&zero=$id
 done;done
 P[$n,00m]=$zero;PR[$n,00m]=$(R "$n" cold 00m 48 1)
 for t in 00p 10p 10m 20p 20m 11m;do
  put production-sector "n${n}-production-${t}" -p short -w example-node-384-1 -N1 -n1 -c48 --threads-per-core=1 --exclusive --mem=32G -t1:00:00 --dependency=afterok:$last "$case" "$snapshot" "$ops" "$(R "$n" production "$t" 48 1)" "$n" sector:$t 48 - 1;last=$id;P[$n,$t]=$id;PR[$n,$t]=$(R "$n" production "$t" 48 1)
 done
 md=afterok;ma=();for t in 00p 00m 10p 10m 20p 20m 11m;do md+=":${P[$n,$t]}";ma+=("$t=${PR[$n,$t]}");done
 put merge "n${n}-merge" -p short -w xeon8474c-512-1 -N1 -n1 -c2 --threads-per-core=1 --mem=4G -t0:30:00 --dependency="$md" "$merge" "$snapshot" "$ops" "$(M "$n")" "$n" "${ma[@]}";mj=$id;last=$id
 points=();for c in 24 48 96;do for r in 1 2 3;do
  put point "n${n}-point-c${c}-r${r}" -p short -w example-node-384-2,example-node-384-3 -N1 -n1 -c"$c" --threads-per-core=1 --mem=32G -t1:00:00 --dependency=afterok:$mj "$case" "$snapshot" "$ops" "$(R "$n" point cacheonly "$c" "$r")" "$n" point-cache-only "$c" "$(M "$n")" "$r";points+=("$id")
 done;done
 pd=afterok;for j in "${points[@]}";do pd+=":$j";done
 put matrix-gate "n${n}-matrix-gate" -p short -w xeon8474c-512-1 -N1 -n1 -c2 --threads-per-core=1 --mem=4G -t0:30:00 --dependency="$pd" "$gate" "$snapshot" "$ops" "$(G "$n" matrix)" "$control" matrix-gate "$n" "merged_cache=$(M "$n")" "subspace_check=$subspace" "point_check=$point";MG[$n]=$id
done
put final-gate n67-final-gate -p short -w xeon8474c-512-1 -N1 -n1 -c2 --threads-per-core=1 --mem=4G -t0:30:00 --dependency=afterok:${MG[6]}:${MG[7]} "$gate" "$snapshot" "$ops" "$(F)" "$control" final-gate 0
[[ ${#ids[@]} == 57 ]]
for held_id in "${ids[@]}";do scontrol show job -o "$held_id";done > "$control/submitted_jobs.scontrol"
python3 -B - "$control/plan.json" "$control/submission.tsv" "$control/submitted_jobs.scontrol" "$control/held_verification.json" <<'PY'
import csv,json,pathlib,re,sys
plan_path,table_path,scontrol_path,output=map(pathlib.Path,sys.argv[1:])
plan=json.loads(plan_path.read_text(encoding="utf-8")); jobs=plan["jobs"]
with table_path.open(encoding="utf-8",newline="") as stream: rows=list(csv.DictReader(stream,delimiter="\t"))
assert len(rows)==len(jobs)==57 and len({x["job_id"] for x in rows})==57
mapping={row["plan_id"]:row["job_id"] for row in rows}; assert set(mapping)=={job["id"] for job in jobs}
lines=scontrol_path.read_text(encoding="utf-8").splitlines(); assert len(lines)==57
by_job={re.search(r"(?:^| )JobId=(\d+)",line).group(1):line for line in lines}; assert set(by_job)==set(mapping.values())
for job in jobs:
    line=by_job[mapping[job["id"]]]
    forbidden_size = "n" + "10"
    assert " JobState=PENDING " in f" {line} " and "example-node-384-4" not in line and forbidden_size not in line.lower()
    assert f'JobName=o5n67-{plan["label"]}-{job["id"]}' in line
    cpus_per_task=re.search(r"(?:^| )CPUs/Task=(\d+)",line)
    requested_cpus=re.search(r"(?:^| )ReqTRES=[^ ]*cpu=(\d+)",line)
    assert cpus_per_task and int(cpus_per_task.group(1))==job["cores"]
    assert requested_cpus and int(requested_cpus.group(1))==job["cores"]
    for dependency in job.get("depends_on",[]): assert mapping[dependency] in line
payload={"schema":1,"held_transaction_verified":True,"job_count":57,
         "job_ids":[row["job_id"] for row in rows],"physical_accepted":False}
output.write_text(json.dumps(payload,sort_keys=True,indent=2)+"\n",encoding="utf-8")
PY
printf 'state=held-verified\njob_count=%s\nphysical_accepted=false\n' "${#ids[@]}">"$control/wave.meta"
sha256sum "$control/submission.tsv" "$control/plan.json" "$control/approved_plan.json" \
 "$control/submitted_jobs.scontrol" "$control/held_verification.json" "$control/wave.meta">"$control/control.sha256"
scontrol release "$(IFS=,;echo "${ids[*]}")";trap - ERR
