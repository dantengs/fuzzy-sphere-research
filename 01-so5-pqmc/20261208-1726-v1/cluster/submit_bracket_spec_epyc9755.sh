#!/bin/bash
set -euo pipefail
WORKDIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "${WORKDIR}"
PYTHON="${PQMC_PYTHON:-/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python}"
FROZEN="${PQMC_FROZEN_FSS:-${PQMC_BRACKET_FROZEN_FSS:-}}"
EXTRA=()
OUT_OVERRIDE=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --frozen-fss|--out-dir)
            [[ $# -ge 2 ]] || { echo "ERROR: $1 needs a path" >&2; exit 1; }
            if [[ "$1" == --frozen-fss ]]; then FROZEN="$2"; else OUT_OVERRIDE="$2"; fi
            shift 2 ;;
        --frozen-fss=*) FROZEN="${1#*=}"; shift ;;
        --out-dir=*) OUT_OVERRIDE="${1#*=}"; shift ;;
        *) EXTRA+=("$1"); shift ;;
    esac
done
set -- "${EXTRA[@]}"
if [[ -z "${FROZEN}" || ! -f "${FROZEN}" ]]; then
    echo 'ERROR: supply --frozen-fss FILE or PQMC_FROZEN_FSS' >&2; exit 1
fi
if [[ ! -f cpp_cpu/libdqcp_cpu.so ]]; then
    echo 'ERROR: missing cpp_cpu/libdqcp_cpu.so; build on target architecture first' >&2; exit 1
fi
# Explicit extra CLI arguments are replayed in both production and analysis.
# Manual coupling flags are forbidden in this production submitter.
for arg in "$@"; do
    case "$arg" in --couplings|--couplings=*|--allow-manual-couplings|--local-test-reason|--local-test-reason=*|--ed-reference|--ed-reference=*|--frozen-spec|--frozen-spec=*|--frozen-spectroscopy|--frozen-spectroscopy=*|--analyze|--merge-shards|--list-tasks|--write-plan|--write-plan=*|--shard-index|--shard-index=*)
        echo 'ERROR: submitter requires a frozen FSS report' >&2; exit 1;;
    esac
done
SUITE="${PQMC_BRACKET_SUITE:-bracket_onebody}"
OUT="${OUT_OVERRIDE:-${PQMC_BRACKET_OUT:-${WORKDIR}/campaigns/bracket_spectroscopy}}"
WORKERS="${PQMC_BRACKET_WORKERS:-256}"
CHAINS="${PQMC_BRACKET_CHAINS:-256}"
MEM="${PQMC_BRACKET_MEM:-240G}"
TIME_LIMIT="${PQMC_BRACKET_TIME:-12:00:00}"
DRY_RUN="${DRY_RUN:-0}"
[[ "${DRY_RUN}" == 0 || "${DRY_RUN}" == 1 ]] || { echo 'ERROR: DRY_RUN must be 0 or 1' >&2; exit 1; }
mkdir -p "${OUT}/logs"
SHARD_ARGS=(--shard-count "${PQMC_BRACKET_SHARDS:-1}")
for arg in "$@"; do
    case "$arg" in --shard-count|--shard-count=*) SHARD_ARGS=(); break;; esac
done
COMMON=(--suite "${SUITE}" --frozen-fss "${FROZEN}" --out-dir "${OUT}"
    --workers "${WORKERS}" --chains "${CHAINS}"
    --warmup "${PQMC_BRACKET_WARMUP:-250}" --sweeps "${PQMC_BRACKET_SWEEPS:-800}"
    --batch-sweeps "${PQMC_BRACKET_BATCH_SWEEPS:-50}"
    --c-theta "${PQMC_BRACKET_C_THETA:-2.6}" --dt "${PQMC_BRACKET_DT:-0.04}"
    "${SHARD_ARGS[@]}" "$@")
"${PYTHON}" cluster/run_cpp_bracket_spectroscopy.py "${COMMON[@]}" --write-plan "${OUT}/campaign_plan.json"
# Use the exact plan argv, including optional shard selectors. Sort longest jobs
# first using descending N. No shell evaluation of task IDs or generated argv.
"${PYTHON}" - "${OUT}/campaign_plan.json" "${DRY_RUN}" "${WORKDIR}" "${PYTHON}" "${WORKERS}" "${MEM}" "${TIME_LIMIT}" <<'PY'
from __future__ import annotations

from pathlib import Path
import datetime
import json
import os
import shlex
import subprocess
import sys
import tempfile

plan_path, dry, workdir, python, workers, mem, time_limit = sys.argv[1:]
plan = json.loads(Path(plan_path).read_text())
out = Path(plan_path).parent
rows = {row['task']['task_id']: row for row in plan['sampled_table']}
commands = plan['production_commands']
commands.sort(key=lambda c: (-rows[c[c.index('--only-task')+1]]['task']['n'], c[c.index('--only-task')+1]))
jobs, rendered, job_ids = [], ['#!/bin/bash', 'set -euo pipefail'], []
env = dict(os.environ, PQMC_WORKDIR=workdir, PQMC_PYTHON=python)

def submit(cmd, fake):
    rendered.append(shlex.join(cmd))
    print(shlex.join(cmd), flush=True)
    if dry == '1':
        return fake
    result = subprocess.run(cmd, env=env, check=True, text=True, capture_output=True)
    if result.stderr:
        print(result.stderr, file=sys.stderr, end='')
    jid = result.stdout.strip().split(';', 1)[0]
    if not jid.isdigit():
        raise RuntimeError('unexpected sbatch output: ' + result.stdout)
    return jid

for index, command in enumerate(commands):
    tid = command[command.index('--only-task')+1]
    # workers is a fingerprinted production parameter, not the analysis allocation.
    count = rows[tid]['task']['workers']
    cmd = ['sbatch', '--parsable', '--cpus-per-task='+str(count), '--mem='+mem,
           '--time='+time_limit, '--job-name=spec_'+tid,
           '--output='+str(out/'logs/%j_%x.out'), '--error='+str(out/'logs/%j_%x.err'), *command[1:]]
    jid = submit(cmd, 'DRY_'+str(index))
    job_ids.append(jid)
    jobs.append({'task_id': tid, 'job_id': jid, 'command': cmd,
                 'fingerprint': rows[tid]['fingerprint']})
    # Preserve partial submission evidence even if a later scheduler call fails.
    (out/'submission_partial.json').write_text(json.dumps({'production_jobs': jobs}, indent=2)+'\n')
if not jobs:
    raise RuntimeError('empty production plan')
dependency = 'afterok:'+':'.join(job_ids)
analysis = plan['analysis_command']
analysis_cmd = ['sbatch', '--parsable', '--dependency='+dependency,
                '--output='+str(out/'logs/%j_analyze.out'), '--error='+str(out/'logs/%j_analyze.err'), *analysis[2:]]
aid = submit(analysis_cmd, 'DRY_ANALYZE')
receipt = {'campaign': 'bracket_spectroscopy', 'dry_run': dry == '1',
           'submitted_at': datetime.datetime.now().astimezone().isoformat(),
           'frozen_fss_source': plan['frozen_fss_source'], 'production_job_count': len(jobs),
           'production_jobs': jobs, 'analysis_job': {'job_id': aid, 'dependency': dependency,
           'dependency_count': len(jobs), 'command': analysis_cmd}}
def atomic(path, data):
    with tempfile.NamedTemporaryFile('w', dir=out, delete=False, encoding='utf-8') as f:
        f.write(data); temporary = f.name
    os.replace(temporary, path)
atomic(out/'submission_commands.sh', '\n'.join(rendered)+'\n')
atomic(out/'submission_receipt.json', json.dumps(receipt, indent=2)+'\n')
print('ANALYZE_JOB='+aid+' dependency='+dependency)
print('RECEIPT='+str(out/'submission_receipt.json'))
PY
