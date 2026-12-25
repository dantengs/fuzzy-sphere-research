#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:10:00
set -eu
DEPLOY=$1
RESULTS=$2
IDS=$3
sacct -j "$IDS" --parsable2 --units=M --format=JobIDRaw,JobName,State,ElapsedRaw,AllocCPUS,ReqMem,TotalCPU,UserCPU,SystemCPU,MaxRSS,NodeList,ExitCode > "$RESULTS/sacct.tsv" 2> "$RESULTS/sacct.error" || true
python3 "$DEPLOY/cluster/summarize.py" "$RESULTS"
