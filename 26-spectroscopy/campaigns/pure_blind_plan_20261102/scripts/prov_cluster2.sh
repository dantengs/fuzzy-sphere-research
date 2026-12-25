#!/bin/bash
# 只读：检查点 SHA（sha256.txt 内容）、关键产物 mtime（epoch）、主链日志。全部输出到 stdout。
cd /nfs/work/researcher || exit 1
T=Tcc_v0.0.1_20261011/results
X=Tcc_XY_Missing_20261017
ckpt () { find "$@" -type f -name sha256.txt 2>/dev/null | while read f; do printf 'CK\t%s\t%s\n' "${f%/sha256.txt}" "$(tr -d ' \n' < "$f" | cut -c1-64)"; done; }
for N in 5 6 7 8 9 10; do ckpt $T/supp_v027_20261016/N$N/kk $T/supp_v027_20261016/N$N/blocks; done
ckpt $T/supp_v0116_20261012/N11/kk $T/supp_v0116_20261012/N11/blocks $T/supp_v0116_20261012/N12/kk $T/supp_v0116_20261012/N12/blocks
for N in 5 6 7 8 9 10 11; do ckpt $X/fullQ/N$N/edges; done; ckpt $T/fullQ_mainchain_20261028/N12/edges
ckpt $X/stageB/half $X/stageB/11 $X/resource_changes/N11_L4raw_KK3_256c_20261020/output $X/rawtarget_20261022/half
stat_ () { for f in "$@"; do [ -e "$f" ] && printf 'MT\t%s\t%s\n' "$f" "$(stat -c %Y "$f")"; done; }
for N in 5 6 7 8 9 10 11 12; do
  if [ $N -le 10 ]; then R=$T/supp_v027_20261016/N$N; else R=$T/supp_v0116_20261012/N$N; fi
  stat_ $R/summary.tsv $R/kk/projected_states.csv
  case $N in 10) O=$T/ope3_20261016/N10_L4; P=$T/parity_20261016/N10_L4;; 11) O=$T/ope3_20261012/N11; P=$T/parity_20261013/N11;; 12) O=$T/ope3_20261012/N12; P=$T/parity_20261013/N12;; *) O=$T/ope3_20261016/N$N; P=$T/parity_20261016/N$N;; esac
  stat_ $O/ope3.toml $O/ope3_three_point.csv $P/parity.csv $P/parity_kk.csv $P/ope3_phiphi_spin_parity.csv $X/fullQ/N$N/xy_blocks_raw.csv $X/stageB/half/N$N/xy_blocks_raw.csv
  # A3 现场：半整数缓存是否有 stale 痕迹，边与窗口的先后
  printf 'STALE\tN%s\t%s\n' $N "$(find $O -name '*stale*' 2>/dev/null | wc -l)"
  e=$(find $O/half/edges -maxdepth 1 -mindepth 1 -type d -printf '%T@\n' 2>/dev/null | sort -n | head -1); w=$(find $O/half/blocks -maxdepth 2 -type d -name 'eig.ckpt' -printf '%T@\n' 2>/dev/null | sort -n | tail -1)
  printf 'HALF\tN%s\tedges_first=%s\teig_last=%s\tn_edges=%s\tn_eig=%s\n' $N "${e:-NA}" "${w:-NA}" "$(find $O/half/edges -maxdepth 1 -mindepth 1 2>/dev/null | wc -l)" "$(find $O/half/blocks -maxdepth 2 -type d -name eig.ckpt 2>/dev/null | wc -l)"
done
stat_ $T/fullQ_mainchain_20261028/N12/xy_blocks_raw.csv
ls $T/ope3_20261016/N9 $T/ope3_20261016/N9/half 2>/dev/null | tr '\n' ' ' | cut -c1-300; echo
echo "== 主链日志"
for j in 4148 4149 4150 4151 4152 4145 4146 4147 3825 3984 4027 4028 4029 3926 3925 3888 3889 5425 3663 3675 3631 3764 3553; do
  f=$(find Tcc_v0.0.1_20261011 -maxdepth 4 -type f -name "*$j*" \( -name '*.out' -o -name '*.log' -o -name '*.err' -o -name 'slurm*' \) -not -path '*/code*' 2>/dev/null | head -1)
  echo "[$j] $f :: $( [ -n "$f" ] && tail -n 1 "$f" | cut -c1-100)"
done
ls Tcc_v0.0.1_20261011 | tr '\n' ' ' | fold -w 170 | tail -n 4; echo
grep -lE 'supp_v027_20261016/N8' Tcc_v0.0.1_20261011/review/n59L4_20261016/* 2>/dev/null | head -5; ls Tcc_v0.0.1_20261011/review/n59L4_20261016 | head -14 | tr '\n' ' '; echo; ls Tcc_v0.0.1_20261011/review/n10L4_20261016 | head -14 | tr '\n' ' '; echo; ls Tcc_v0.0.1_20261011/review/supp_20261012 | head -40 | tr '\n' ' ' | fold -w 170; echo
grep -nE '^\s*(N|g|segment_checkpoint|out|nev|lmax)\s*=' $T/supp_v0116_20261012/N11_L4.toml $T/supp_v0116_20261012/N12a_v027.toml $T/supp_v0116_20261012/N12b_v027.toml | cut -c1-150
