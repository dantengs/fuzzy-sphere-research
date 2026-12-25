#!/bin/bash
set -euo pipefail
[[ $# == 2 ]]
base=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914
deploy="$base/deployments/n8-gemini-gpt-20260920-central-e"
run="$base/runs/n8-central-e"
gate="$run/$1"
[[ "$1" =~ ^code_regression_[0-9]+_[0-9]{8}T[0-9]{6}Z$ ]]
[[ "$2" =~ ^[a-f0-9]{64}$ ]]
python3 - "$gate/status.tsv" "$2" <<'PY'
import sys
rows = [line.rstrip('\n').split('\t') for line in open(sys.argv[1])]
expected = {'main_code_regression','robust_code_regression','python_contract_tests','job'}
found = {}
for row in rows:
    if row[0] in expected:
        assert row[0] not in found, row
        assert row[1:3] == ['exit_zero','0'], row
        assert row[5] == 'n8-gemini-gpt-20260920-central-e', row
        assert row[6] == sys.argv[2], row
        found[row[0]] = row
assert set(found) == expected, found
print('All four final code-gate records verified')
PY
cmp "$gate/source_deploy.sha256" "$gate/source_stage.sha256"
(cd "$deploy" && sha256sum -c --quiet deployment_sources.sha256)
bash -n "$deploy/cluster_n8/n8_q11_two_stage.sbatch"
squeue -u researcher -o '%.10i %.12T %.12M %.28j'
mkdir -p "$run/q11" "$run/scheduler"
cd "$run/scheduler"
sbatch --parsable --job-name=n8-e-q11 --exclude=example-node-384-0 "$deploy/cluster_n8/n8_q11_two_stage.sbatch" "$deploy" "$base/baselines/pre_kimi_q11_snapshot_20260920" "$run/q11"
