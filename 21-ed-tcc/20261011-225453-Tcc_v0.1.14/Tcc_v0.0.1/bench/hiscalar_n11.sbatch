#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-4
#SBATCH --nodes=1 --ntasks=1 --exclusive --mem=360G
#SBATCH --time=72:00:00
#SBATCH --job-name=Tcc_hiscalar11
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/logs/hiscalar11-%j.out
# N11 singlet tower (continuation of job 3334's N11 directory with v0.1.13: per-attempt target
# checkpoints, stage digests, physics report).  Finished blocks / stages are reused.
source /nfs/work/researcher/Tcc_v0.0.1_20261011/env.sh
R=/nfs/work/researcher/Tcc_v0.0.1_20261011; cd $R; C=$R/code_v0113/v0113/Tcc_v0.0.1
O=$R/results/hiscalar_3334; L=$R/logs/hiscalar11-$SLURM_JOB_ID
export TCC_GIT_COMMIT=$(cat $R/code_v0113/COMMIT)
JL="$JULIA --startup-file=no --project=$TCC_PROJECT"
for attempt in 1 2 3; do       # automatic restart: every stage resumes from its checkpoints
  /usr/bin/time -v $JL --threads=128 $C/bin/tcc.jl $O/hi_N11.toml >> $L-N11.log 2>&1 && break
  echo "attempt $attempt failed, resuming"; sleep 30
done
grep -E "STAGE_DONE|STAGE_SKIP|TCC_PIPELINE|Maximum resident|Elapsed \(|ERROR" $L-N11.log | tail -20
cat $O/N11/physics_report.toml 2>/dev/null | head -60
echo HISCALAR11_DONE
