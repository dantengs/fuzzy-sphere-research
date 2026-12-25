#!/bin/bash
set -euo pipefail
cd "$(dirname "$(realpath "$0")")"
exec 9>launch.lock
flock -n 9
for n in 0 3 4; do
    if grep -q "^half$n[[:space:]]" receipt.tsv; then continue; fi
    cpus=512
    if [[ $n = 0 ]]; then cpus=508; fi
    id=$(sbatch --parsable -p normal -N1 -n1 --constraint=epyc9755 -w "example-node-384-$n" --threads-per-core=2 -c"$cpus" --mem=286G -t 08:00:00 -J "ej_half9755_$n" --chdir="$PWD/../source_8924d773" --output="$PWD/logs/%x_%j.out" --error="$PWD/logs/%x_%j.err" "$PWD/half.sh" "$n")
    printf "half%s\t%s\t%s\n" "$n" "$id" "$(date -Is)" | tee -a receipt.tsv
done
