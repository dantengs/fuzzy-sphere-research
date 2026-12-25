#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-3
#SBATCH --nodes=1 --ntasks=1 --exclusive --mem=360G
#SBATCH --time=24:00:00
#SBATCH --job-name=Tcc_v0111_final2
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/logs/final2-%j.out
source /nfs/work/researcher/Tcc_v0.0.1_20261011/env.sh
R=/nfs/work/researcher/Tcc_v0.0.1_20261011; cd $R; C=$R/code_v0111/v0111/Tcc_v0.0.1
O=$R/results/final2_$SLURM_JOB_ID; mkdir -p $O; L=$R/logs/final2-$SLURM_JOB_ID
export TCC_GIT_COMMIT=$(cat $R/code_v0111/COMMIT)
JL="$JULIA --startup-file=no --project=$TCC_PROJECT"; T="/usr/bin/time -v"
D11=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/checkpoints/n11_gstar_k40/segment_spaces.ckpt
PROD=/nfs/work/researcher/Zhou005_N11Complete_20261010/production/results
cat > $O/n11.toml <<EOT
[run]
N = 11
g = 0.9753477137817606
out = "$O/n11"
[basis]
segment_checkpoint = "$D11"
[spectrum]
lmax = 2
nev = 40
exchange = false
tol = 1e-8
residency = "all"
concurrency = 1
[threads]
native = 8
action = 64
workers = 64
tile = 64
build_blas = 16
solver_blas = 16
[targets]
initial_nev = 48
max_nev = 256
[kk]
cache = "$R/kk_cache"
[kk.legacy_calibration]
coefficients = [-755.7433015281274, 742.0870816175697]
alpha = 0.6274643111551614
EOT
echo "== J1 N11 full spectrum via unified entry (64 threads, as Job 3328)"
$T $JL --threads=64 $C/bin/tcc.jl $O/n11.toml basis spectrum summary > $L-n11.log 2>&1 || echo "FAIL J1"
grep -E "STAGE_DONE|TCC_PIPELINE|Maximum resident|Elapsed \(|Percent of CPU" $L-n11.log
$JL $C/bench/cmp_spectra.jl $R/results/t5_3328/N11_X0/spectrum.tsv $O/n11/spectrum.tsv
grep -A6 "\[stages.summary\]" $O/n11/manifest.toml | grep -E "^F|^E0|^EJ|^ET"
echo "== J2 N11 pair (1,1) concurrency 1 vs 3 (192 threads)"
for K in 1 3; do
cat > $O/n11_c$K.toml <<EOT
[run]
N = 11
g = 0.9753477137817606
out = "$O/n11_c$K"
stages = ["basis", "spectrum"]
[basis]
segment_checkpoint = "$D11"
[spectrum]
blocks = [[1,1,0],[1,1,1],[1,1,2]]
nev = 40
exchange = false
tol = 1e-8
residency = "all"
concurrency = $K
[threads]
native = 8
action = 192
workers = 192
tile = 64
EOT
$T $JL --threads=192 $C/bin/tcc.jl $O/n11_c$K.toml > $L-n11c$K.log 2>&1 || echo "FAIL J2 c$K"
grep -E "STAGE_DONE spectrum|Maximum resident|Elapsed \(|Percent of CPU" $L-n11c$K.log
done
$JL $C/bench/cmp_spectra.jl $O/n11_c1/spectrum.tsv $O/n11_c3/spectrum.tsv
echo "== J6 N12 minimal residency (fixed: H operators kept for C2)"
$T $JL --threads=128 $C/bench/b13_residency.jl 12 minimal $R/scratch/N12_split $O/b13 1 1 2 0.95 > $L-b13minimal.log 2>&1 || echo "FAIL J6"
grep -E "B13|Maximum resident|Elapsed \(" $L-b13minimal.log
echo "== J5 N11 targets + KK (legacy calibration gate) + OPE on the J1 run"
$T $JL --threads=64 $C/bin/tcc.jl $O/n11.toml > $L-n11kk.log 2>&1 || echo "FAIL J5"
grep -E "STAGE_DONE|STAGE_SKIP|TCC_PIPELINE|Maximum resident|Elapsed \(|Percent of CPU|ERROR" $L-n11kk.log
$JL $C/bench/cmp_kk.jl $O/n11 $PROD
cat $O/n11/ope/ope.toml 2>/dev/null | head -30
echo FINAL2_DONE
