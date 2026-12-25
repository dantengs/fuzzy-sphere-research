#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-3
#SBATCH --nodes=1 --ntasks=1 --exclusive --mem=360G
#SBATCH --time=10:00:00
#SBATCH --job-name=Tcc_v018_final
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/logs/final-%j.out
source /nfs/work/researcher/Tcc_v0.0.1_20261011/env.sh
R=/nfs/work/researcher/Tcc_v0.0.1_20261011; cd $R; C=$R/code_v018/v018/Tcc_v0.0.1
O=$R/results/final_$SLURM_JOB_ID; mkdir -p $O; L=$R/logs/final-$SLURM_JOB_ID
export TCC_GIT_COMMIT=$(cat $R/code_v018/COMMIT)
JL="$JULIA --startup-file=no --project=$TCC_PROJECT"
T="/usr/bin/time -v"
D11=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/checkpoints/n11_gstar_k40
D12=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/inputs/N12/segment_spaces.ckpt
echo "== J0 canonical code-tree digest (Linux)"; $JL -e "include(\"$C/src/Tcc.jl\"); println(\"TREE \", Tcc.tree_digest(\"$C\"))"
df -h $R | tail -1
echo "== J4 KK/Gamma2 edges N11 (0,0), v0.1.8 vs Job 3329 reference"
$T $JL --threads=64 $C/bench/b7_edges.jl 11 $D11 tcc $O/b7_N11_tcc 64 > $L-b7.log 2>&1 || echo "FAIL J4"
grep -E "B7_DONE|Maximum resident|Elapsed \(" $L-b7.log
$JL $C/bench/compare_edges.jl $R/results/b7_3329/N11_ref $O/b7_N11_tcc | tail -2
echo "== J3 N12 residency (pair (1,1), L=2)"
AV=$(df --output=avail -BG $R | tail -1 | tr -dc 0-9)
if [ "$AV" -gt 150 ]; then
  S12=$R/scratch/N12_split; mkdir -p $R/scratch
  [ -d $S12/space_2 ] || $T $JL --threads=64 $C/bench/b13_residency.jl 12 split $D12 $S12 1 1 2 0.95 > $L-b13split.log 2>&1 || echo "FAIL split"
  grep -E "B13|Maximum resident|Elapsed \(" $L-b13split.log
  for M in pair minimal; do
    $T $JL --threads=128 $C/bench/b13_residency.jl 12 $M $S12 $O/b13 1 1 2 0.95 > $L-b13$M.log 2>&1 || echo "FAIL $M"
    grep -E "B13|Maximum resident|Elapsed \(" $L-b13$M.log
  done
else
  echo "SKIP J3: only ${AV}G free"
fi
echo "== J1 N11 full spectrum via unified entry (64 threads, as Job 3328)"
cat > $O/n11.toml <<EOT
[run]
N = 11
g = 0.9753477137817606
out = "$O/n11"
stages = ["basis", "spectrum", "summary"]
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
EOT
$T $JL --threads=64 $C/bin/tcc.jl $O/n11.toml > $L-n11.log 2>&1 || echo "FAIL J1"
grep -E "STAGE_DONE|TCC_PIPELINE|Maximum resident|Elapsed \(|Percent of CPU" $L-n11.log
$JL $C/bench/cmp_spectra.jl $R/results/t5_3328/N11_X0/spectrum.tsv $O/n11/spectrum.tsv
grep -E "^F|^E0|^EJ|^ET" $O/n11/manifest.toml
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
echo FINAL_DONE
