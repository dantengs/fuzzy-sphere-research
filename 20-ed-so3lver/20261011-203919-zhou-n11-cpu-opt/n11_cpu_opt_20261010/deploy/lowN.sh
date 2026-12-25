#!/bin/bash
set -euo pipefail
source /nfs/work/researcher/Zhou005_N11CPUOpt_20261010/deploy/environment.sh
OUT=$ROOT/validation/job-$SLURM_JOB_ID
mkdir -p "$OUT"
"$PYTHON" "$ROOT/deploy/package_gate.py" "$ROOT" "$OUT/package.json"
"$JULIA" --startup-file=no --threads=1 "$ROOT/deploy/parse_gate.jl" "$ROOT" "$OUT/parse.toml"
"$PYTHON" "$ROOT/review/check_immutable_physics.py" --output "$OUT/immutable.json"
"$JULIA" --startup-file=no --threads=1 "$ROOT/migration/test_import.jl" "$OUT/import_contract.toml"
for N in 4 6; do
  var=LOWN_N${N}_SOURCE
  for mode in reference candidate; do
    code=$ROOT/production
    [[ $mode == reference ]] && code=$ROOT/reference/production
    echo "BEGIN N${N}_${mode}_full_production $(date -u +%FT%TZ)"
    "$JULIA" --startup-file=no --project="$FUZZIFIED_PROJECT" --threads=4 "$code/tests/smoke.jl" "$N" "${!var}" "$OUT/${mode}_N$N"
  done
  if [[ $N == 6 ]]; then
    "$JULIA" --startup-file=no --project="$FUZZIFIED_PROJECT" --threads=4 "$ROOT/reference/production/code/extend_targets.jl" "$OUT/reference_N6/profile.toml" 0 1
    "$JULIA" --startup-file=no --project="$FUZZIFIED_PROJECT" --threads=4 "$ROOT/reference/production/code/run_kk.jl" "$OUT/reference_N6/profile.toml" 0 1
    "$JULIA" --startup-file=no --project="$FUZZIFIED_PROJECT" --threads=4 "$ROOT/production/code/pair_runner.jl" "$OUT/candidate_N6/profile.toml" 0 1
  fi
  "$JULIA" --startup-file=no --project="$FUZZIFIED_PROJECT" --threads=4 "$ROOT/production/tests/cache_semantics.jl" "$N" "${!var}" "$OUT/cache_N$N"
  pairs=0:0
  [[ $N == 6 ]] && pairs=0:0,0:1
  profile=$OUT/candidate_N$N/profile.toml
  "$JULIA" --startup-file=no --project="$FUZZIFIED_PROJECT" --threads=4 "$ROOT/production/tests/kk_sharing_correctness.jl" "$profile" "$OUT/sharing_N$N" "$pairs"
  "$JULIA" --startup-file=no --project="$FUZZIFIED_PROJECT" --threads=4 "$ROOT/production/tests/kk_gamma_fixture.jl" "$profile" "$OUT/gamma_N$N"
  "$JULIA" --startup-file=no --project="$FUZZIFIED_PROJECT" --threads=1 "$ROOT/review/compare_production.jl" "$OUT/reference_N$N/results" "$OUT/candidate_N$N/results" 0 0 "$OUT/comparison_N${N}_00.toml"
  if [[ $N == 6 ]]; then
    "$JULIA" --startup-file=no --project="$FUZZIFIED_PROJECT" --threads=1 "$ROOT/review/compare_production.jl" "$OUT/reference_N6/results" "$OUT/candidate_N6/results" 0 1 "$OUT/comparison_N6_01.toml"
  fi
  for rank in 0 2; do
    dir=$OUT/gamma_N$N/gamma_r${rank}_L0_L${rank}
    opts=()
    [[ $rank == 2 ]] && opts=(--normalization-reference "$OUT/ope_N${N}_r0.json")
    "$PYTHON" "$ROOT/review/compare_projected_ope.py" --comparison "$OUT/comparison_N${N}_00.toml" --gamma "$dir/matrix.csv" --identity "$dir/identity.toml" --gamma-sha "$(sha256sum "$dir/matrix.csv" | cut -d' ' -f1)" --identity-sha "$(sha256sum "$dir/identity.toml" | cut -d' ' -f1)" --output "$OUT/ope_N${N}_r${rank}.json" "${opts[@]}"
  done
  bash "$ROOT/audit/integration.sh" "$OUT" "$N"
  for mode in reference candidate; do
    code=$ROOT/production/code
    [[ $mode == reference ]] && code=$ROOT/reference/production/code
    "$JULIA" --startup-file=no --project="$FUZZIFIED_PROJECT" --threads=4 "$ROOT/benchmark/run_case.jl" "$code" "$profile" "$OUT/benchmark_${mode}_N$N" 2 0 0 full
  done
  "$JULIA" --startup-file=no --project="$FUZZIFIED_PROJECT" --threads=1 "$ROOT/review/compare_results.jl" "$OUT/benchmark_reference_N$N" "$OUT/benchmark_candidate_N$N" "$OUT/benchmark_compare_N$N.toml"
done
"$JULIA" --startup-file=no --project="$FUZZIFIED_PROJECT" --threads=1 "$ROOT/review/export_identity.jl" "$ROOT/production/profile.toml" "$OUT/n11_identity.toml"
"$PYTHON" "$ROOT/deploy/lowN_manifest.py" "$OUT"
"$PYTHON" "$ROOT/review/aggregate_lowN.py" "$OUT/manifest.json" "$OUT/scientific_acceptance.toml" --candidate-code "$ROOT/production/code" --reference-code "$ROOT/reference/production/code"
echo "LOWN_ACTUAL_TESTS_FINISHED $(date -u +%FT%TZ)"
