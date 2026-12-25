#!/usr/bin/env bash
# Synthetic publication fixtures only.  No scheduler and no scientific roots.

set -euo pipefail
source "${1:?pass path to clusterseu_20260905_kk_common.sh}"
fixture_base="$(mktemp -d /tmp/dqcp-kk-publication.XXXXXX)"
job_root="$fixture_base"
mkdir "$job_root/results"
kind=n9
SECTOR=0
SLURM_JOB_ID=999999
started_utc=synthetic
monitor_pid=''

make_fixture() {
  RUN_ROOT="$job_root/results/clusterseu_prod_20260905_kk_$1"
  mkdir "$RUN_ROOT"
  printf 'kind=n9\nsector=0\n' > "$RUN_ROOT/launch.meta"
  for name in summary.csv k2_spectrum.csv k2_sensitivity.csv generator_coefficients.csv \
    sector_diagnostics.csv projection_coefficients.jls projected_ope.csv validation.log \
    sstat_live.log compute_step.id validation_step.id; do
    printf 'synthetic_fixture\n' > "$RUN_ROOT/$name"
  done
}

make_fixture success
validation_status=PASS
(trap kk_production_exit EXIT; exit 0)
[[ -s "$RUN_ROOT/SUCCESS" && -s "$RUN_ROOT/VALIDATED" && ! -e "$RUN_ROOT/FAILED" ]]
success_root="$RUN_ROOT"

make_fixture failed_compute
validation_status=COMPUTING
set +e
(trap kk_production_exit EXIT; exit 7)
rc=$?
set -e
[[ "$rc" -eq 7 && -s "$RUN_ROOT/FAILED" && ! -e "$RUN_ROOT/SUCCESS" ]]

make_fixture missing_output
validation_status=PASS
mv "$RUN_ROOT/projected_ope.csv" "$RUN_ROOT/projected_ope.missing"
set +e
(trap kk_production_exit EXIT; exit 0)
rc=$?
set -e
[[ "$rc" -ne 0 && -s "$RUN_ROOT/FAILED" && ! -e "$RUN_ROOT/SUCCESS" ]]

make_fixture marker_failure
mkdir "$RUN_ROOT/VALIDATED"
validation_status=PASS
set +e
(trap kk_production_exit EXIT; exit 0)
rc=$?
set -e
[[ "$rc" -eq 4 && -s "$RUN_ROOT/FAILED" && ! -e "$RUN_ROOT/SUCCESS" && ! -e "$RUN_ROOT/VALIDATED" ]]
grep -qx 'exit_code=4' "$RUN_ROOT/exit.meta"
grep -qx 'validation_status=MARKER_PUBLICATION_FAILED' "$RUN_ROOT/exit.meta"

printf 'PUBLICATION_TESTS=4/4 fixture=%s success_root=%s\n' "$fixture_base" "$success_root"
