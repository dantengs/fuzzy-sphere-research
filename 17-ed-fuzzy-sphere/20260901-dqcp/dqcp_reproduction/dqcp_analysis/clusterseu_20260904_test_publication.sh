#!/usr/bin/env bash
# Small synthetic fixtures only; never touches scientific outputs.
set -euo pipefail
helper=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project/dqcp_analysis/clusterseu_20260904_common.sh
expected_helper_sha=1324b1e3eaf8ebb527a57b6a266b777734de989db048619b16b4236eaa577efd
[[ "$(sha256sum "$helper" | cut -d' ' -f1)" == "$expected_helper_sha" ]]
source "$helper"
fixture_base=$(mktemp -d /tmp/clusterseu-publication-test.XXXXXX)
job_root="$fixture_base"
mkdir "$job_root/results"
kind=spectrum
SECTOR=14
SLURM_JOB_ID=999999
started_utc=synthetic_test
monitor_pid=''
fixture() {
  RUN_ROOT="$job_root/results/clusterseu_prod_$1"
  mkdir "$RUN_ROOT"
  printf 'kind=spectrum\nsector=14\nworker_sha256=%s\nhelper_sha256=%s\nvalidator_sha256=%s\n' "$spectrum_sha" "$expected_helper_sha" "$validator_sha" > "$RUN_ROOT/launch.meta"
  for name in sector_14.csv validation.log sstat_live.log compute_step.id validation_step.id; do printf 'synthetic_fixture\n' > "$RUN_ROOT/$name"; done
}
fixture success
validation_status=PASS
(trap production_exit EXIT; exit 0)
check_passed_root "$RUN_ROOT" spectrum 14
echo TEST_VALIDATED_PUBLICATION_PASS
success_root="$RUN_ROOT"
fixture failed_exit
validation_status=COMPUTING
set +e
(trap production_exit EXIT; exit 7)
rc=$?
set -e
[[ "$rc" == 7 && ! -e "$RUN_ROOT/SUCCESS" && "$(meta_value "$RUN_ROOT/exit.meta" exit_code)" == 7 ]]
echo TEST_FAILURE_HAS_NO_SUCCESS_PASS
fixture missing_output
validation_status=PASS
mv "$RUN_ROOT/sector_14.csv" "$RUN_ROOT/synthetic_renamed.csv"
set +e
(trap production_exit EXIT; exit 0)
rc=$?
set -e
[[ "$rc" != 0 && ! -e "$RUN_ROOT/SUCCESS" ]]
echo TEST_MISSING_OUTPUT_HAS_NO_SUCCESS_PASS
printf 'tamper\n' >> "$success_root/sector_14.csv"
if bash -euo pipefail -c 'source "$1"; job_root="$2"; expected_helper_sha="$3"; check_passed_root "$4" spectrum 14' _ "$helper" "$job_root" "$expected_helper_sha" "$success_root"; then
  echo 'ERROR tampered predecessor accepted' >&2; exit 1
fi
echo TEST_TAMPERED_PREDECESSOR_REJECTED_PASS
printf 'PUBLICATION_TESTS=4/4 fixtures=%s\n' "$fixture_base"
