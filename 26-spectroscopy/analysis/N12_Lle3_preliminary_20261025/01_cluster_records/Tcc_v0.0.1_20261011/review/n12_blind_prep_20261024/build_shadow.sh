#!/bin/bash
# Build the N12 shadow run (login node, after kkext classify 5442 has finished).
# State = 3888 run (N12a blocks, targets, kk) + N12_kkext projections/edges for the four target-only sectors.
# Data are hard links (same filesystem): later rewrites by 3889 replace directory entries, not these inodes.
set -euo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
R=$B/results/supp_v0116_20261012/N12; E=$B/results/supp_v0116_20261012/N12_kkext
S=$B/results/N12_shadow_20261024
CLS=$B/review/kkhelper_20261021/N12/kkext2_N12_classify-5442.out
grep -q KKEXT_JOB_DONE $CLS || { echo "SHADOW_FAIL classify 5442 not done"; exit 1; }
test -e $S && { echo "SHADOW_FAIL $S exists"; exit 1; }
mkdir -p $S/blocks $S/targets $S/kk/projections $S/kk/edges

# run-level files (small copies) and the read-only split segment store
for f in manifest.toml spectrum.tsv summary.tsv stages.tsv stages_targets.tsv coverage.toml physics_report.toml physics_primaries.csv; do
  cp -p $R/$f $S/
done
ln -s $R/segment_split $S/segment_split
sed "s#^out = .*#out = \"$S\"#" $R/coverage_run.toml > $S/coverage_run.toml
grep -q "^out = \"$S\"" $S/coverage_run.toml

# the eight N12a spectrum blocks (3888); the four N12b-type sectors stay target-only
for k in s0_s0_L0 s0_s0_L2 s0_s1_L1 s0_s1_L3 s0_s2_L0 s0_s2_L1 s0_s2_L2 s0_s2_L3; do cp -al $R/blocks/$k $S/blocks/$k; done

# targets as 3888 left them: (0,0) L0/L4 were empty and have since been renamed *.rejected by 3889
for a in 0 1 2; do for l in 0 1 2 3 4; do
  k=s0_s${a}_L${l}; src=$R/targets/$k.ckpt
  [ -d $R/targets/$k.rejected.ckpt ] && src=$R/targets/$k.rejected.ckpt
  [ -d $src ] && cp -al $src $S/targets/$k.ckpt
done; done

# kk: run (3888) files + kkext projections/edges renamed to the run's naming
for f in calibration.ckpt; do cp -al $R/kk/$f $S/kk/$f; done
for f in channel_coverage.csv diagnostics.toml projected_states.csv; do cp -p $R/kk/$f $S/kk/run3888_$f; done
cp -p $E/kk/ext_channel_coverage.csv $E/kk/ext_projected_states.csv $S/kk/
for p in $R/kk/projections/*.ckpt; do cp -al $p $S/kk/projections/; done
for p in $R/kk/edges/*.ckpt; do cp -al $p $S/kk/edges/; done
for p in $E/kk/projections/ext_*.ckpt; do n=$(basename $p); t=$S/kk/projections/${n#ext_}; test -e $t && { echo "SHADOW_FAIL collision $t"; exit 1; }; cp -al $p $t; done
for p in $E/kk/edges/ext_*.ckpt; do n=$(basename $p); t=$S/kk/edges/${n#ext_}; test -e $t && { echo "SHADOW_FAIL collision $t"; exit 1; }; cp -al $p $t; done

# provenance
{ echo "# N12 shadow run, built $(date -Is) by build_shadow.sh"
  echo "# run=$R kkext=$E classify_job=5442"
  cd $S && find blocks targets kk -name sha256.txt | sort | xargs sha256sum; } > $S/SHADOW_MANIFEST.txt
ls $S/blocks | tr '\n' ' '; echo; ls $S/targets | tr '\n' ' '; echo; ls $S/kk/projections | tr '\n' ' '; echo
echo "SHADOW_DONE $(ls $S/kk/projections | wc -l) projections, $(ls $S/kk/edges | wc -l) edges"
