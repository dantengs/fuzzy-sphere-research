#!/usr/bin/env bash

# Fail-closed control jobs for the bounded N=6 -> N=7 benchmark matrix.
# SNAPSHOT OPERATIONS FRESH_GATE_ROOT CONTROL resource-gate|matrix-gate|final-gate N [KEY=VALUE ...]
set -euo pipefail
[[ $# -ge 6 ]]

snapshot=$(realpath -e -- "$1")
operations=$(realpath -e -- "$2")
gate_root=$3
control=$(realpath -e -- "$4")
role=$5
nm=$6
shift 6
extras=("$@")

shared=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829
run_parent="$shared/results/fitzpatrick_continuation_20260904"
export JULIA_DEPOT_PATH="$shared/depot" JULIA_NUM_THREADS=1 JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
[[ "$snapshot" == "$shared/versions/fitz_f7e1013" ]]
[[ "$(dirname -- "$operations")" == "$shared/versions" ]]
[[ "${operations##*/}" =~ ^fitz_f7e1013_n67opt_[0-9a-f]{16}$ ]]
[[ "$control" == "$run_parent"/n67opt_*_control ]]
[[ "$(realpath -e -- "$(dirname -- "$gate_root")")" == "$run_parent" ]]
[[ "${gate_root##*/}" =~ ^n67opt_[A-Za-z0-9._-]+_gate$ ]]
[[ ! -e "$gate_root" && ! -L "$gate_root" ]]
[[ "$(hostname -s)" != example-node-384-4 ]]
[[ -f "$control/plan.json" && -f "$control/approved_plan.json" ]]
cmp --silent "$control/plan.json" "$control/approved_plan.json"
case "$role" in
  resource-gate|matrix-gate) [[ "$nm" == 6 || "$nm" == 7 ]];;
  final-gate) [[ "$nm" == 0 ]];;
  *) echo "unsupported gate role" >&2; exit 2;;
esac
for item in "${extras[@]}"; do
  [[ "$item" =~ ^[A-Za-z][A-Za-z0-9_]*=/.+ ]]
done

mkdir -- "$gate_root"
phase=source-verification
finish() {
  local rc=$?
  trap - EXIT
  {
    printf 'exit_code=%s\nlast_phase=%s\nrole=%s\nnm=%s\nphysical_accepted=false\n' \
      "$rc" "$phase" "$role" "$nm"
    date -u +finished_utc=%Y-%m-%dT%H:%M:%SZ
  } > "$gate_root/exit.meta.tmp"
  mv -T -- "$gate_root/exit.meta.tmp" "$gate_root/exit.meta"
  if [[ "$rc" -eq 0 ]]; then
    (
      cd "$gate_root"
      sha256sum -- exit.meta | awk '{print $1}' > exit.meta.complete.sha256.tmp
      mv -T -- exit.meta.complete.sha256.tmp exit.meta.complete.sha256
      find . -type f ! -name 'completion.sha256*' -printf '%P\0' \
        | sort -z | xargs -0 sha256sum -- > completion.sha256.tmp
      mv -T -- completion.sha256.tmp completion.sha256
    ) || rc=1
  fi
  exit "$rc"
}
trap finish EXIT

(cd "$snapshot" && sha256sum --strict -c snapshot.sha256) > "$gate_root/source_verification.log"
(cd "$operations" && sha256sum --strict -c operations.sha256) > "$gate_root/operations_verification.log"
(cd "$control" && sha256sum --strict -c control.sha256) > "$gate_root/control_verification.log"
scontrol show job -o "$SLURM_JOB_ID" > "$gate_root/effective_job.scontrol"
{
  printf 'job_id=%s\nnode=%s\nrole=%s\nnm=%s\nsnapshot=%s\noperations=%s\ncontrol=%s\n' \
    "$SLURM_JOB_ID" "$(hostname -s)" "$role" "$nm" "$snapshot" "$operations" "$control"
  printf 'physical_accepted=false\n'
  printf 'extra=%s\n' "${extras[*]:-}"
  date -u +started_utc=%Y-%m-%dT%H:%M:%SZ
} > "$gate_root/launch.meta"

verify_case_root() {
  local root=$1 expected_kind=$2
  [[ -d "$root" && ! -L "$root" ]]
  (cd "$root" && sha256sum --strict -c completion.sha256)
  python3 -B - "$root" "$expected_kind" <<'PY'
import hashlib, json, pathlib, sys
root, kind = pathlib.Path(sys.argv[1]), sys.argv[2]
def check_marker(path):
    marker = pathlib.Path(str(path) + ".complete.sha256")
    assert path.is_file() and not path.is_symlink()
    assert marker.is_file() and not marker.is_symlink()
    assert marker.read_text(encoding="ascii").strip() == hashlib.sha256(path.read_bytes()).hexdigest()
meta = {}
exit_path = root / "exit.meta"
check_marker(exit_path)
for line in exit_path.read_text(encoding="utf-8").splitlines():
    key, value = line.split("=", 1); meta[key] = value
assert meta.get("exit_code") == "0" and meta.get("last_phase") == "benchmark-case-completed"
assert meta.get("physical_accepted") == "false"
resource = root / "resource_gate.json"; check_marker(resource)
r = json.loads(resource.read_text(encoding="utf-8"))
assert r.get("resource_gate_passed") is True and r.get("physical_accepted") is False
gate = root / ("point_gate.json" if kind == "point" else "sector_gate.json")
check_marker(gate); g = json.loads(gate.read_text(encoding="utf-8"))
assert g.get("physical_accepted") is False
assert (g.get("local_gate_passed") is True if kind == "point" else g.get("sector_gate_passed") is True)
PY
}

if [[ "$role" == resource-gate ]]; then
  phase=pilot-root-resolution
  pilot_root=$(python3 -B - "$control/plan.json" "$nm" <<'PY'
import json, pathlib, sys
plan=json.loads(pathlib.Path(sys.argv[1]).read_text(encoding="utf-8")); nm=int(sys.argv[2])
roots=[x["root"] for x in plan["cases"] if x["role"]=="pilot" and x["nm"]==nm]
assert len(roots)==1
print(roots[0])
PY
)
  phase=pilot-resource-and-numerical-gate
  verify_case_root "$pilot_root" sector > "$gate_root/pilot_verification.log"
  python3 -B - "$gate_root/resource_gate.json" "$pilot_root" "$nm" <<'PY'
import hashlib, json, os, pathlib, sys, tempfile
output, root, nm=pathlib.Path(sys.argv[1]), sys.argv[2], int(sys.argv[3])
payload={"schema":1,"resource_stage_passed":True,"nm":nm,"pilot_root":root,
         "physical_accepted":False,"scope":"pilot resource/numerical release gate"}
data=(json.dumps(payload,sort_keys=True,indent=2)+"\n").encode(); output.write_bytes(data)
pathlib.Path(str(output)+".complete.sha256").write_text(hashlib.sha256(data).hexdigest()+"\n",encoding="ascii")
PY
  phase=resource-gate-completed
  exit 0
fi

if [[ "$role" == matrix-gate ]]; then
  phase=matrix-plan-extraction
  mkdir -- "$gate_root/subspaces"
  python3 -B - "$control/plan.json" "$gate_root" "$snapshot" "$nm" <<'PY'
import json, pathlib, sys
plan_path, root, snapshot, nm=pathlib.Path(sys.argv[1]),pathlib.Path(sys.argv[2]),sys.argv[3],int(sys.argv[4])
plan=json.loads(plan_path.read_text(encoding="utf-8"))
cold=[x for x in plan["cases"] if x["nm"]==nm and x["role"]=="cold-sector" and x["sector"]=="00m"]
points=[x for x in plan["cases"] if x["nm"]==nm and x["role"]=="point"]
assert len(cold)==9 and len(points)==9
reference=[x for x in cold if x["cores"]==48 and x["repeat"]==1]
assert len(reference)==1
with (root/"cold_pairs.tsv").open("x",encoding="utf-8",newline="\n") as stream:
    for item in cold: stream.write(f'{item["id"]}\t{reference[0]["root"]}/cache\t{item["root"]}/cache\n')
point_plan={"nm":nm,"snapshot":snapshot,"reference_id":f"n{nm}-point-c48-r1",
            "points":[{"id":x["id"],"cores":x["cores"],"repeat":x["repeat"],"root":x["root"]+"/point"} for x in points]}
(root/"point_plan.json").write_text(json.dumps(point_plan,sort_keys=True,indent=2)+"\n",encoding="utf-8")
PY
  phase=merged-cache-post-full-receipt
  python3 -B - "$control/plan.json" "$gate_root/merged_cache_post.json" "$nm" <<'PY'
import hashlib,json,pathlib,sys
def digest(path):
    value=hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b""): value.update(block)
    return value.hexdigest()
plan=json.loads(pathlib.Path(sys.argv[1]).read_text(encoding="utf-8")); output=pathlib.Path(sys.argv[2]); nm=int(sys.argv[3])
items=[x for x in plan["jobs"] if x["role"]=="merge" and x["nm"]==nm]; assert len(items)==1
cache=pathlib.Path(items[0]["cache"]); assert cache.is_dir() and not cache.is_symlink()
manifest=cache/"merge_manifest.json"; marker=cache/"merge_manifest.json.complete.sha256"
assert marker.read_text(encoding="ascii").strip()==hashlib.sha256(manifest.read_bytes()).hexdigest()
merged=json.loads(manifest.read_text(encoding="utf-8")); assert merged["merge_passed"] is True and merged["nm"]==nm
rows=[]
for sector,receipt in sorted(merged["sectors"].items()):
    source=pathlib.Path(receipt["cache_data"]); data=cache/source.name; complete=pathlib.Path(str(data)+".complete.sha256")
    assert data.is_file() and not data.is_symlink() and complete.is_file() and not complete.is_symlink()
    data_digest=digest(data); assert data_digest==receipt["cache_sha256"]
    assert data.stat().st_ino==source.stat().st_ino and data.stat().st_dev==source.stat().st_dev
    rows.append({"sector":sector,"path":str(data),"sha256":data_digest,"bytes":data.stat().st_size})
assert len(rows)==7
payload={"schema":1,"nm":nm,"cache":str(cache),"full_cache_post_verified":True,
         "entries":rows,"physical_accepted":False}
content=(json.dumps(payload,sort_keys=True,indent=2)+"\n").encode();output.write_bytes(content)
pathlib.Path(str(output)+".complete.sha256").write_text(hashlib.sha256(content).hexdigest()+"\n",encoding="ascii")
PY
  phase=cold-subspace-comparisons
  julia="$shared/runtime/julia-1.10.12/bin/julia"
  while IFS=$'\t' read -r case_id reference_cache candidate_cache; do
    "$julia" --compiled-modules=no --startup-file=no --threads=1 \
      --project="$snapshot/dqcp_reproduction" \
      "$operations/compare_fitzpatrick_n67_cache_subspaces.jl" \
      "$reference_cache" "$candidate_cache" "$nm" "$gate_root/subspaces/$case_id.toml" \
      > "$gate_root/subspaces/$case_id.log" 2>&1
  done < "$gate_root/cold_pairs.tsv"
  phase=cold-subspace-index
  PYTHONPATH="$operations" python3 -B - "$gate_root/subspaces" "$gate_root/subspace_index.json" "$nm" <<'PY'
import hashlib, json, pathlib, sys
from parse_n67_toml import top_level
directory, output, nm=pathlib.Path(sys.argv[1]),pathlib.Path(sys.argv[2]),int(sys.argv[3])
rows=[]
for path in sorted(directory.glob("*.toml")):
    marker=pathlib.Path(str(path)+".complete.sha256")
    assert marker.read_text(encoding="ascii").strip()==hashlib.sha256(path.read_bytes()).hexdigest()
    row=top_level(path.read_text(encoding="utf-8")); assert row.get("passed") is True
    rows.append({"id":path.stem,"sha256":hashlib.sha256(path.read_bytes()).hexdigest(),
                 "max_sin_principal_angle":row["max_sin_principal_angle"],
                 "max_spectrum_difference":row["max_spectrum_difference"]})
assert len(rows)==9
payload={"schema":1,"nm":nm,"pair_count":len(rows),"subspace_compare_passed":True,
         "max_sin_principal_angle":max(x["max_sin_principal_angle"] for x in rows),
         "max_spectrum_difference":max(x["max_spectrum_difference"] for x in rows),
         "pairs":rows,"physical_accepted":False}
data=(json.dumps(payload,sort_keys=True,indent=2)+"\n").encode(); output.write_bytes(data)
pathlib.Path(str(output)+".complete.sha256").write_text(hashlib.sha256(data).hexdigest()+"\n",encoding="ascii")
PY
  phase=point-replay-comparison
  PYTHONPATH="$operations:$snapshot/dqcp_reproduction/o5_run" python3 -B \
    "$operations/check_fitzpatrick_n67_point.py" compare "$gate_root/point_plan.json" \
    "$gate_root/point_replay_compare.json" > "$gate_root/point_replay_compare.log"
  phase=matrix-aggregate-gate
  python3 -B "$operations/check_fitzpatrick_n67_matrix.py" "$control" --phase "N$nm" \
    --output "$gate_root/matrix_report.json" > "$gate_root/matrix_report.log"
  phase=matrix-gate-completed
  exit 0
fi

phase=final-matrix-aggregate
python3 -B "$operations/check_fitzpatrick_n67_matrix.py" "$control" --phase final \
  --output "$gate_root/final_report.json" > "$gate_root/final_report.log"
phase=final-gate-completed
