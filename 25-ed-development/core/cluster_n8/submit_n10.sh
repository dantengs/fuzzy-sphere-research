#!/bin/bash
# Submit the N=10 staged O5 pipeline. Memory-driven layout (smoke 2407/2412 +
# vector attempt 2414): scalar and vector peak RSS are both ~500 GiB and
# structural (assembly intermediate live set; --heap-size-hint does not cap it),
# so all four sectors use the 1.5 TB node, serialized in anchor order
# scalar -> stress -> {descendant, vector} (descendant/vector windows need the
# stress anchor; stress only needs scalar's). The analysis job follows with
# afterok on all four. See docs/n10-plan-20260915.md.
set -euo pipefail
DEPLOY=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/round2_20260915
OUT=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/n10_pipeline_round2_20260915
MODEL=o5
N=10
mkdir -p "$OUT"
BIG=example-node-1536-0      # 1.5 TB
X512B=example-node-512-0     # 488 GiB (analysis only: operators reload from checkpoints)
J_SCALAR=$(sbatch --parsable -t 12:00:00 --nodelist=$BIG -J o5-n10-scalar \
  "$DEPLOY/cluster_n8/run_n10_sector.sbatch" "$DEPLOY" "$OUT" "$MODEL" "$N" scalar)
echo "scalar      $J_SCALAR  $BIG  12h"
J_STRESS=$(sbatch --parsable -t 48:00:00 --nodelist=$BIG -J o5-n10-stress \
  --dependency=afterok:$J_SCALAR --export=ALL,HEAP_HINT=1200G \
  "$DEPLOY/cluster_n8/run_n10_sector.sbatch" "$DEPLOY" "$OUT" "$MODEL" "$N" stress)
echo "stress      $J_STRESS  $BIG  48h  afterok:$J_SCALAR"
J_DESC=$(sbatch --parsable -t 24:00:00 --nodelist=$BIG -J o5-n10-descendant \
  --dependency=afterok:$J_STRESS --export=ALL,HEAP_HINT=1200G \
  "$DEPLOY/cluster_n8/run_n10_sector.sbatch" "$DEPLOY" "$OUT" "$MODEL" "$N" descendant)
echo "descendant  $J_DESC  $BIG  24h  afterok:$J_STRESS"
J_VECTOR=$(sbatch --parsable -t 12:00:00 --nodelist=$BIG -J o5-n10-vector \
  --dependency=afterok:$J_STRESS \
  "$DEPLOY/cluster_n8/run_n10_sector.sbatch" "$DEPLOY" "$OUT" "$MODEL" "$N" vector)
echo "vector      $J_VECTOR  $BIG  12h  afterok:$J_STRESS"
J_ANA=$(sbatch --parsable -t 24:00:00 --nodelist=$X512B -J o5-n10-analysis \
  --dependency=afterok:$J_SCALAR:$J_VECTOR:$J_STRESS:$J_DESC --export=ALL,HEAP_HINT=400G \
  "$DEPLOY/cluster_n8/run_n10_analysis.sbatch" "$DEPLOY" "$OUT" "$MODEL" "$N")
echo "analysis    $J_ANA  $X512B  24h  afterok:all"
{
  echo -e "job\tjob_id\tnode\ttime_limit\tdependency"
  echo -e "scalar\t$J_SCALAR\t$BIG\t12:00:00\t-"
  echo -e "stress\t$J_STRESS\t$BIG\t48:00:00\tafterok:$J_SCALAR"
  echo -e "descendant\t$J_DESC\t$BIG\t24:00:00\tafterok:$J_STRESS"
  echo -e "vector\t$J_VECTOR\t$BIG\t12:00:00\tafterok:$J_STRESS"
  echo -e "analysis\t$J_ANA\t$X512B\t24:00:00\tafterok:$J_SCALAR:$J_VECTOR:$J_STRESS:$J_DESC"
} | tee "$OUT/jobs.tsv"
