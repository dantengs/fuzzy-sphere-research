#!/usr/bin/env bash
set -euo pipefail
umask 077

base=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830
control="$base/results/dqcp_spectrum_ope_post_control_20260907_v4"
payload="$control/payload"
stage="$payload/clusterseu_20260907_full_spectrum_ope_post_v4.slurm.sh"
atlas="$base/results/clusterseu_prod_20260905_dqcp_full_spectrum_cache_v5/atlas_v6"
coverage="$base/results/clusterseu_prod_20260905_dqcp_full_spectrum_kk_v8/merged/coverage_disposition.csv"
kk="$base/results/clusterseu_prod_20260905_dqcp_full_spectrum_kk_v8/merged"
n9="$base/results/clusterseu_prod_20260905_kk_n9_projected_ope"
n10="$base/results/clusterseu_prod_20260905_kk_n10_cached_projected_ope_v3"
out="$base/results/clusterseu_post_20260907_dqcp_spectrum_ope_analysis_v4"
failed_v1="$base/results/clusterseu_post_20260905_dqcp_spectrum_ope_analysis_v1"
receipt="$control/submission.receipt"
pending="$control/submission.pending"
ack_required=I_APPROVE_DQCP_STAGE_C_V4_20260907

mode=test-only
ack=""
for arg in "$@"; do
  case "$arg" in
    --mode=*) mode=${arg#*=} ;;
    --ack=*) ack=${arg#*=} ;;
    *) echo "unknown argument: $arg" >&2; exit 2 ;;
  esac
done
[[ "$mode" == test-only || "$mode" == submit ]] || { echo "invalid mode" >&2; exit 2; }

job_id() {
  local raw=$1
  raw=${raw%%;*}
  [[ "$raw" =~ ^[0-9]+$ ]] || return 2
  printf '%s' "$raw"
}

regular_file() {
  [[ -f "$1" && ! -L "$1" && -s "$1" ]] || {
    echo "invalid regular file: $1" >&2
    exit 2
  }
}

[[ "$(id -un)" == researcher ]] || { echo "wrong job owner" >&2; exit 2; }
regular_file "$control/deployment.sha256"
regular_file "$payload/sha256.txt"
regular_file "$stage"
(cd "$control" && sha256sum --strict --check deployment.sha256 >/dev/null)
(cd "$payload" && sha256sum --strict --check sha256.txt >/dev/null)
[[ -d "$failed_v1/full_spectrum" && ! -L "$failed_v1" && ! -e "$failed_v1/SUCCESS" ]] || {
  echo "missing preserved failed-v1 evidence" >&2
  exit 2
}
[[ ! -e "$out" && ! -L "$out" ]] || { echo "refuse existing v4 analysis root" >&2; exit 2; }
grep -qx 'status=PASS' "$atlas/SUCCESS"
grep -qx 'status=PASS' "$kk/VALIDATED"
grep -qx 'status=PASS' "$n9/SUCCESS"
grep -qx 'status=PASS' "$n10/SUCCESS"
(cd "$n9" && sha256sum --strict --check sha256.txt >/dev/null)
(cd "$n10" && sha256sum --strict --check sha256.txt >/dev/null)

if squeue -h -u researcher -o '%j' | grep -qx 'dqcp-spectrum-ope-post-v4'; then
  echo "conflicting Stage-C v4 writer already queued" >&2
  exit 2
fi

DQCP_TEST_TMPDIR="${TMPDIR:-/tmp}" \
  python3 "$payload/test_extrapolate_dqcp_full_spectrum_n6_n10_20260905_v1.py"
python3 - "$payload/extrapolate_dqcp_full_spectrum_n6_n10_20260905_v1.py" "$atlas" "$coverage" <<'PY'
from __future__ import annotations
import collections
import importlib.util
import pathlib
import sys

script, atlas, coverage = map(pathlib.Path, sys.argv[1:])
spec = importlib.util.spec_from_file_location("stage_c_v4_full_spectrum", script)
assert spec and spec.loader
module = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = module
spec.loader.exec_module(module)
inventory, sources = module.load_inventory(atlas, coverage)
windows = collections.Counter((int(row["nm"]), row["analysis_window"]) for row in inventory)
expected = {
    (6, "inside_Delta_le_5p5"): 209, (6, "retained_outside_fit_window"): 737,
    (7, "inside_Delta_le_5p5"): 217, (7, "retained_outside_fit_window"): 752,
    (8, "inside_Delta_le_5p5"): 214, (8, "retained_outside_fit_window"): 761,
    (9, "inside_Delta_le_5p5"): 215, (9, "retained_outside_fit_window"): 476,
    (10, "inside_Delta_le_5p5"): 206, (10, "retained_outside_fit_window"): 497,
}
if len(inventory) != 4284 or windows != expected:
    raise SystemExit(f"full-input coverage mismatch: rows={len(inventory)} windows={windows}")
outside = [row for row in inventory if row["analysis_window"] == "retained_outside_fit_window"]
if len(outside) != 3223 or any(row["kk_classification"] != module.OUTSIDE_STATUS for row in outside):
    raise SystemExit("outside-window disposition mapping mismatch")
print("full_input_preflight=PASS rows=4284 saved=1061 outside=3223")
PY

sbatch --test-only "$stage"
echo "preflight=PASS mode=$mode model_id=so5_dqcp_sp4_half_filled full_rows=4284 saved=1061 outside=3223"
[[ "$mode" == submit ]] || exit 0
[[ "$ack" == "$ack_required" ]] || { echo "exact approval acknowledgement required" >&2; exit 2; }
[[ ! -e "$receipt" && ! -L "$receipt" && ! -e "$pending" && ! -L "$pending" ]] || {
  echo "submission receipt already exists" >&2
  exit 2
}

printf 'status=SUBMITTING\nstarted_at=%s\nmodel_id=so5_dqcp_sp4_half_filled\noutput_root=%s\n' \
  "$(date -Is)" "$out" > "$pending"
job=$(job_id "$(sbatch --parsable "$stage")")
printf 'status=SUBMITTED\nsubmitted_at=%s\nmodel_id=so5_dqcp_sp4_half_filled\nstage_c=%s\noutput_root=%s\npayload_manifest_sha256=%s\ncoverage_sha256=%s\n' \
  "$(date -Is)" "$job" "$out" \
  "$(sha256sum "$payload/sha256.txt" | awk '{print $1}')" \
  "$(sha256sum "$coverage" | awk '{print $1}')" > "$pending"
mv -- "$pending" "$receipt"
echo "submit_complete stage_c=$job receipt=$receipt"
