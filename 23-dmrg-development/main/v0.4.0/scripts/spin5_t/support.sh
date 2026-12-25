#!/bin/bash
# Run from the archived trial-02 directory. Only list ZIP member names.
set -euo pipefail
export LC_ALL=C
out="${1:?pass an unused output directory}"
mkdir "$out"
printf 'job\tgeneration\tcut\tparticles\ta\tb\tshifted_2Lz\n' >"$out/sectors.tsv"
for j in 44634 44638 44640 44642;do
    grep -q 'JobState=COMPLETED' "logs/$j.final"
    for fp in trial-"$j"/cp/generation_*/state.npz;do
        folder="$(dirname "$fp")"
        num="${folder##*_}"
        expected="$(cat "$folder/COMPLETE")"
        echo "$expected  $folder/manifest.json" |sha256sum --quiet -c -
        sha256sum "$folder/manifest.json" >>"$out/manifests.sha256"
        unzip -Z1 "$fp"|sort|awk -F_ -v j="$j" -v n="$num" '
            NF==5 && $1>0 {
                sub(/\.npy$/,"",$5)
                printf "%d\t%d\t%d\t%d\t%d\t%d\t%d\n",j,n,$1,$2,$3,$4,$5
            }' >>"$out/sectors.tsv"
    done
done
(cd "$out";sha256sum sectors.tsv manifests.sha256 >receipts.sha256)
