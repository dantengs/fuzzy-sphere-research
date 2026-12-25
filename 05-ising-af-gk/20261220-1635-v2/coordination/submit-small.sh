#!/bin/bash
set -euo pipefail
umask 077
set -o noclobber
ops=/nfs/work/researcher/ising_af_gk_v2_20261220_ops
run=/nfs/work/researcher/ising_af_gk_v2_20261220_run_small
py="$ops/runtime/bin/python"
cd "$ops"
printf '%s  %s\n' 4840e7ba8a5d81a3ef915318652614c25a72f2a84f3f1a443fa682e8f1364086 pre-execution-registration.json | sha256sum -c --quiet -
cd "$ops/custody_tools"
printf '%s  %s\n' bcc0cf7f522f5d5e27fd541de8c7b85acfd126b945b5f965a4b4d7ff14549b23 capture_lock.py 97a98c95ae68223176240ed69efbe894287dd36b0224df71012d2e5c85cd2932 watch_terminal.py | sha256sum -c --quiet -
cd "$run"
sha256sum -c --quiet deployment.sha256
mkdir "$ops/submission-small-once"
for role in ed mc; do
  reply=$(sbatch --parsable "$run/scripts/$role.sbatch")
  job="${reply%%;*}"
  [[ "$job" =~ ^[0-9]+$ ]]
  printf '%s\n' "$reply" > "$ops/submission-small-once/$role.reply"
  printf '%s\n' "$job" > "$ops/observations/$role-$job.submission.txt"
  observer="$ops/observations/$role-$job"
  nohup "$py" -B -E -s "$ops/custody_tools/watch_terminal.py" --run "$run" --role "$role" --job "$job" --output "$observer" --poll-seconds 5 > "$ops/observations/$role-$job.observer.stdout" 2> "$ops/observations/$role-$job.observer.stderr" < /dev/null &
  printf '%s\n' "$!" > "$ops/observations/$role-$job.observer.pid"
  printf 'role=%s job=%s observer=%s\n' "$role" "$job" "$observer"
done
