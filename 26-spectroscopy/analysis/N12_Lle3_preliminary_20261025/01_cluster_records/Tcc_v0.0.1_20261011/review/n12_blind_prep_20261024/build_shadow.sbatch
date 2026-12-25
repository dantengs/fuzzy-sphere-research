#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=4G
#SBATCH --constraint=epyc9755 --exclude=example-node-384-[0,2,4]
#SBATCH --time=01:00:00
#SBATCH --job-name=n12prep_shadow
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/n12_blind_prep_20261024/build_shadow-%j.out
# Hard-link only (no data copied); submit with --dependency=afterok:5442.
P=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/n12_blind_prep_20261024
bash $P/build_shadow.sh > $P/build_shadow.log 2>&1; RC=$?
cat $P/build_shadow.log; exit $RC
