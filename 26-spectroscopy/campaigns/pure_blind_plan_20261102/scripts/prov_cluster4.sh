#!/bin/bash
# 只读：核对日志末行，以及 N11 半整数边（10-13 15:42）由哪个作业写出
cd /nfs/work/researcher/Tcc_v0.0.1_20261011/logs || exit 1
for f in n59L4_20261016-N*-41*.out; do
  printf '%s :: ' "$f"; grep -aE 'JOB_DONE|JOB_END|DONE$' "$f" | tail -n 1 | cut -c1-80
done
for j in 4145 4146 4147 4029 3926 3925 3889 3663 3675 5813; do
  for f in *-$j*.out *$j.out; do
    [ -f "$f" ] || continue
    printf '%s :: ' "$f"; tail -n 1 "$f" | cut -c1-80
  done
done | sort -u
echo "== N11 half edge writer"
grep -alE 'OPE3_EDGE half_gamma2_r0_phi_L0|half_gamma2_r0_phi_L0' *ope3*N11* halfpre* 2>/dev/null | while read -r f; do
  printf '%s :: ' "$f"; grep -a 'half_gamma2_r0_phi_L0' "$f" | head -n 1 | cut -c1-100
  stat -c '%y' "$f" | cut -c1-16
done
echo "== logs around 10-13 15:42"
find . -maxdepth 1 -type f -newermt '2026-10-13 14:30' ! -newermt '2026-10-13 17:00' -printf '%TY-%Tm-%Td %TH:%TM %f\n' | sort | cut -c1-90 | head -n 30
echo "== ope3 N11 files"
cd ../results/ope3_20261012/N11 2>/dev/null && ls -la --time-style=long-iso | cut -c1-110 | head -n 15
for f in ope3.toml manifest.toml run_manifest.toml; do [ -f "$f" ] && { echo "-- $f"; grep -nE 'code_tree|job|half_' "$f" | head -n 8 | cut -c1-110; }; done
