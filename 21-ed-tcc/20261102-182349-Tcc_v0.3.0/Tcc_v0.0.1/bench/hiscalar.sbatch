#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-4
#SBATCH --nodes=1 --ntasks=1 --exclusive --mem=360G
#SBATCH --time=48:00:00
#SBATCH --job-name=Tcc_hiscalar
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/logs/hiscalar-%j.out
# High singlet tower S, S', S'', ... : (0,0) exchange-even sector only, KK on the singlet channel,
# phi x phi towers.  N10 (tuned g*) then N11 (g* of Job 2946/3270).
source /nfs/work/researcher/Tcc_v0.0.1_20261011/env.sh
R=/nfs/work/researcher/Tcc_v0.0.1_20261011; cd $R; C=$R/code_v0112/v0112/Tcc_v0.0.1
O=$R/results/hiscalar_$SLURM_JOB_ID; mkdir -p $O; L=$R/logs/hiscalar-$SLURM_JOB_ID
export TCC_GIT_COMMIT=$(cat $R/code_v0112/COMMIT)
JL="$JULIA --startup-file=no --project=$TCC_PROJECT"; T="/usr/bin/time -v"
mk() {   # N g segckpt out [tune]
cat > $O/hi_N$1.toml <<EOT
[run]
N = $1
g = $2
out = "$4"
stages = ["basis", $5 "spectrum", "targets", "kk", "ope", "summary"]
[basis]
segment_checkpoint = "$3"
[tune]
start = 0.9437
bounds = [0.85, 1.10]
[spectrum]
blocks = [[0,0,0],[0,1,1]]
lmax = 0
nev = 12
exchange = true
tol = 1e-9
residency = "all"
[spectrum.parity_nev]
s0_s0_L0 = [200, 8]
[threads]
native = 8
action = 128
workers = 128
tile = 64
build_blas = 16
solver_blas = 16
[targets]
initial_nev = 200
max_nev = 1600
target_parity = "plus"
pairs = [[0,0]]
[kk]
pairs = [[0,0]]
lmax = 0
cache = "$R/kk_cache"
[ope]
half = false
edges = [[0,0,0]]
EOT
}
mk 10 '"tuned"' /nfs/work/researcher/Zhou_v005_ParallelTune_20261006/inputs/N10/segment_spaces.ckpt $O/N10 '"tune",'
mk 11 0.9753477137817606 /nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/checkpoints/n11_gstar_k40/segment_spaces.ckpt $O/N11 ''
for N in 10 11; do
  echo "== N$N high singlet tower"
  $T $JL --threads=128 $C/bin/tcc.jl $O/hi_N$N.toml > $L-N$N.log 2>&1 || echo "FAIL N$N"
  grep -E "STAGE_DONE|TUNE g|TCC_PIPELINE|Maximum resident|Elapsed \(|ERROR" $L-N$N.log | tail -20
  grep -E '"projected_t0.25","C2_0' $O/N$N/ope/phi_phi_towers.csv | head -12
done
echo HISCALAR_DONE
