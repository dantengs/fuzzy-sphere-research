#!/bin/bash
# 只读：stale 痕迹、历次配置的 g、定标点序列、half 目录来源日志。
cd /nfs/work/researcher || exit 1
T=Tcc_v0.0.1_20261011/results
echo "== stale"; find $T/ope3_20261012/N11 -name '*stale*' | head; f=$(find $T/ope3_20261012/N11 -name '*stale*' | head -1); [ -n "$f" ] && ls -la --time-style=long-iso "$f" | cut -c1-150 | head -6
echo "== 历次配置 g"; grep -HE '^g *=' $T/supp_v0116_20261012/*.toml | sed -E 's#.*/##' | cut -c1-70
echo "== ope3 N11/N12 half 边与窗口"; for N in 11 12; do O=$T/ope3_20261012/N$N/half; echo "-- N$N"; ls -la --time-style=long-iso $O/edges | tail -n +2 | awk '{print $6,$7,$8}' | cut -c1-60; find $O/blocks -maxdepth 2 | sed "s#$O/##" | tr '\n' ' ' | cut -c1-200; echo; find $O/blocks -maxdepth 2 -type d -name 'eig.ckpt*' -printf '%TY-%Tm-%Td %TH:%TM %p\n' | sed "s#$O/##"; done
grep -lE 'ope3_20261012/N11|ope3_20261012/N12' Tcc_v0.0.1_20261011/review/*/* 2>/dev/null | head -14 | sed 's#.*/review/##' | tr '\n' ' '; echo
for j in 3698 3632 3926 5425 3663; do f=$(ls Tcc_v0.0.1_20261011/logs/*$j* 2>/dev/null | grep -E '\.out$' | head -1); echo "[$j] $f"; [ -n "$f" ] && grep -E 'half|HALF' "$f" | grep -iE 'reuse|cache|load|solve|g *=|edge' | head -5 | cut -c1-140; done
echo "== N5-9 定标点"; for N in 5 6 7 8 9; do f=$T/cov_v0114/N$N/tune/selected_g.toml; awk '/^\[\[points\]\]/{p=1;next} p&&/^g *=/{printf "%s ",$3} p&&/^F *=/{printf "(%.2e) ",$3;p=0}' $f | sed "s/^/N$N: /"; echo; done
echo "== N10 3068 定标点"; f=Zhou_v0.0.4_N10LockedTune_20261003/results/scan/selected_g.toml; awk '/points/{p=1} p&&/^g *=/{printf "%s ",$3} p&&/^F *=/{printf "(%.2e) ",$3}' $f; echo
echo "== N11"; f=Zhou_v0.0.3_so5n11_20260924/results/g-overlap-n11.toml; ls -la --time-style=long-iso $f | cut -c30-; grep -nE '^(g|F|gstar|root|start|N) *=' $f | cut -c1-90 | head -30; grep -cE 'points' $f; head -c 900 $f | cut -c1-150
echo "== N12"; python3 - <<'PY'
import json
d=json.load(open('Zhou_v005_ParallelTune_20261006/results/N12_scan/selected_g.json'))
print({k:(d[k] if not isinstance(d[k],(list,dict)) else type(d[k]).__name__) for k in list(d)[:24]})
for k in ('points','history','evaluations','physical_points'):
    if k in d and isinstance(d[k],list): print(k,[(round(p.get('g'),7),round(p.get('F'),8)) for p in d[k] if isinstance(p,dict) and 'g' in p][:20])
PY
grep -nE '"?start"?|G0|initial_g' Zhou_v005_ParallelTune_20261006/results/N12_scan/identity.toml 2>/dev/null | head -5
echo "== 窗口数据（敏感性，不是生产）"; ls review/N10_windows_20261030/results | tr '\n' ' ' | cut -c1-200; echo
