#!/usr/bin/env bash
#SBATCH --job-name=dqcp-spectrum-ope-post-v4
#SBATCH --partition=normal
#SBATCH --exclude=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --no-requeue
#SBATCH --output=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/dqcp_spectrum_ope_post_control_20260907_v4/logs/stage-c-%j.out
#SBATCH --error=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/dqcp_spectrum_ope_post_control_20260907_v4/logs/stage-c-%j.err

set -euo pipefail
umask 077

base=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830
control="$base/results/dqcp_spectrum_ope_post_control_20260907_v4"
payload="$control/payload"
atlas="$base/results/clusterseu_prod_20260905_dqcp_full_spectrum_cache_v5/atlas_v6"
kk="$base/results/clusterseu_prod_20260905_dqcp_full_spectrum_kk_v8/merged"
out="$base/results/clusterseu_post_20260907_dqcp_spectrum_ope_analysis_v4"
n9="$base/results/clusterseu_prod_20260905_kk_n9_projected_ope"
n10="$base/results/clusterseu_prod_20260905_kk_n10_cached_projected_ope_v3"
failed_v1="$base/results/clusterseu_post_20260905_dqcp_spectrum_ope_analysis_v1"

regular_file() {
  [[ -f "$1" && ! -L "$1" && -s "$1" ]] || {
    echo "invalid regular file: $1" >&2
    exit 2
  }
}

[[ "$(id -un)" == researcher ]] || { echo "wrong job owner" >&2; exit 2; }
regular_file "$payload/sha256.txt"
(cd "$payload" && sha256sum --strict --check sha256.txt)
[[ -d "$failed_v1/full_spectrum" && ! -L "$failed_v1" && ! -e "$failed_v1/SUCCESS" ]] || {
  echo "missing preserved failed-v1 evidence" >&2
  exit 2
}
grep -qx 'status=PASS' "$atlas/SUCCESS"
grep -qx 'status=PASS' "$kk/VALIDATED"
grep -qx 'status=PASS' "$n9/SUCCESS"
grep -qx 'status=PASS' "$n10/SUCCESS"
(cd "$n9" && sha256sum --strict --check sha256.txt)
(cd "$n10" && sha256sum --strict --check sha256.txt)
[[ ! -e "$out" && ! -L "$out" ]] || { echo "refuse existing v4 analysis root" >&2; exit 2; }
mkdir -- "$out"

printf 'status=RUNNING\ncontract=dqcp-spectrum-ope-postprocess/v4\njob_id=%s\nstarted_at=%s\n' \
  "${SLURM_JOB_ID:-unknown}" "$(date -Is)" > "$out/run.meta"

finish() {
  code=$?
  printf 'exit_code=%s\nfinished_at=%s\n' "$code" "$(date -Is)" > "$out/exit.meta.tmp"
  mv -- "$out/exit.meta.tmp" "$out/exit.meta"
  exit "$code"
}
trap finish EXIT

python3 "$payload/extrapolate_dqcp_full_spectrum_n6_n10_20260905_v1.py" \
  --atlas-root "$atlas" \
  --coverage "$kk/coverage_disposition.csv" \
  --bootstrap-roots "$payload/bootstrap_lambda19_roots_raw57.csv" \
  --outdir "$out/full_spectrum"

python3 "$payload/extrapolate_dqcp_ope_n6_n10_20260905_v2.py" \
  --input "$payload/nm6_projected_ope.csv" \
  --input "$payload/nm7_projected_ope.csv" \
  --input "$payload/nm8_projected_ope.csv" \
  --input "$n9/projected_ope.csv" \
  --input "$n10/projected_ope.csv" \
  --bootstrap-parameters "$payload/bootstrap_lambda19_parameters.csv" \
  --declared-pairs "$payload/bootstrap_fuzzy_declared_pairs.csv" \
  --outdir "$out/ope"

[[ -f "$out/full_spectrum/SUCCESS" && -f "$out/ope/SUCCESS" ]] || {
  echo "missing child SUCCESS marker" >&2
  exit 2
}
(cd "$out" && find full_spectrum ope -type f -print0 | sort -z | xargs -0 sha256sum > sha256.txt)
manifest_sha=$(sha256sum "$out/sha256.txt" | awk '{print $1}')
{
  echo 'status=PASS'
  echo 'contract=dqcp-spectrum-ope-postprocess/v4'
  echo "payload_manifest_sha256=$(sha256sum "$payload/sha256.txt" | awk '{print $1}')"
  echo "kk_validation_sha256=$(sha256sum "$kk/VALIDATED" | awk '{print $1}')"
  echo "output_manifest_sha256=$manifest_sha"
} > "$out/SUCCESS.tmp"
mv -- "$out/SUCCESS.tmp" "$out/SUCCESS"
echo "status=PASS out=$out"
