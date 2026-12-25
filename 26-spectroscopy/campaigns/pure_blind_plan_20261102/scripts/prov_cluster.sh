#!/bin/bash
# 只读：作业记录、日志与输出目录的对应关系。输出到 stdout，不写集群。
cd /nfs/work/researcher/Tcc_v0.0.1_20261011 || exit 1
echo "== JOBS.txt"; for f in review/supp_20261012/JOBS.txt review/n59L4_20261016/JOBS.txt review/n10L4_20261016/JOBS.txt review/ope3_20261012/JOBS.txt review/parity_20261013/JOBS.txt; do echo "--- $f"; [ -f $f ] && cut -c1-150 $f | tail -n 45; done
echo "== review 目录"; ls review | tr '\n' ' ' | fold -w 170; echo
echo "== 按作业号找日志尾"
for j in 4148 4149 4150 4151 4152 4145 4146 4147 3825 3984 4027 4028 4029 3926 3925 3888 3889 5425 3663 3675 5813; do
  f=$(find review results -maxdepth 3 -type f \( -name "*$j*.out" -o -name "*$j*.log" \) 2>/dev/null | head -1)
  echo "[$j] $f :: $( [ -n "$f" ] && tail -n 1 "$f" | cut -c1-110)"
done
cd /nfs/work/researcher/Tcc_XY_Missing_20261017
echo "== XY"; ls jobs | head -30 | tr '\n' ' ' | fold -w 170; echo; ls logs | wc -l; ls logs | sed -E 's/[-_.][0-9_]+.*$//' | sort | uniq -c | head -14
for j in 4212 4213 4214 4219 4220 4221_10 4221_11 4222 4887 5279 5327; do f=$(find logs resource_changes rawtarget_20261022/logs -type f -name "*$j*" 2>/dev/null | grep -E '\.(out|log)$' | head -1); echo "[$j] $f :: $( [ -n "$f" ] && tail -n 1 "$f" | cut -c1-110)"; done
sed -n 1,30p stageA_submission_receipt.json | cut -c1-140
for N in 5 8 10 11; do echo "--- fullQ/N$N"; ls fullQ/N$N | tr '\n' ' ' | cut -c1-170; echo; done
for N in 5 8 10; do echo "--- half/N$N"; ls stageB/half/N$N stageB/half/N$N/windows 2>/dev/null | tr '\n' ' ' | cut -c1-170; echo; grep -E 'script_sha|g *=|segment' stageB/half/N$N/input_binding.toml 2>/dev/null | cut -c1-120 | head -5; done
ls resource_changes; find resource_changes/N11_L4raw_KK3_256c_20261020 -maxdepth 2 | head -14
ls rawtarget_20261022/half/N9 2>/dev/null | head; ls rawtarget_20261022/code 2>/dev/null
cd /nfs/work/researcher/blind_pd_20261021; echo "== 导出日志"; ls -la --time-style=long-iso logs | tail -n +2 | cut -c28- | head -14; ls review_v035 | head; cat export_N12_20261025/SOURCES.txt 2>/dev/null | cut -c1-140 | head -14
echo "== 定标记录"
cd /nfs/work/researcher
for N in 5 6 7 8 9; do f=Tcc_v0.0.1_20261011/results/cov_v0114/N$N/tune/selected_g.toml; echo "N$N $(grep -E '^tcc_version' $f) $(grep -E '^physical_points' $f) start=$(grep -E '^start' Tcc_v0.0.1_20261011/results/cov_v0114/N$N.toml) "; done
sed -n 1,22p Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/approved_gstar.toml 2>/dev/null | cut -c1-110
python3 - <<'PY' 2>/dev/null
import json
d=json.load(open('Zhou_v005_ParallelTune_20261006/results/N12_scan/selected_g.json'))
print({k:d[k] for k in d if k in('g','F','bracket','bracket_width','status','N','start','physical_points','evaluated_points')})
print(list(d)[:20])
PY
