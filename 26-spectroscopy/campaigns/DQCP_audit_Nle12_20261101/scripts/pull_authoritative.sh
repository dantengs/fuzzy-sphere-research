#!/bin/bash
# 打包 Tcc 权威目录里的文本数据（不含检查点），只读被打包目录，tar 放在审查目录。
cd /nfs/work/researcher || exit 1
O=review/audit_Nle12_20261101/pull; mkdir -p "$O"
T=Tcc_v0.0.1_20261011/results
pack () { # N dirs...
  N=$1; shift
  : > "$O/N$N.list"
  for d in "$@"; do
    find "$d" -type f \( -name '*.csv' -o -name '*.tsv' -o -name '*.toml' -o -name '*.json' \) -size -200M \
      ! -name '*.writer.lock' 2>/dev/null >> "$O/N$N.list"
  done
  tar czf "$O/N$N.tgz" -T "$O/N$N.list"
  echo "N$N files=$(wc -l < "$O/N$N.list") size=$(stat -c %s "$O/N$N.tgz")"
}
for N in 5 6 7 8 9; do pack $N $T/supp_v027_20261016/N$N $T/ope3_20261016/N$N $T/parity_20261016/N$N Tcc_XY_Missing_20261017/fullQ/N$N Tcc_XY_Missing_20261017/stageB/half/N$N Tcc_XY_Missing_20261017/stageB/11/N$N; done
pack 10 $T/supp_v027_20261016/N10 $T/ope3_20261016/N10_L4 $T/parity_20261016/N10_L4 Tcc_XY_Missing_20261017/fullQ/N10 Tcc_XY_Missing_20261017/stageB/half/N10
pack 11 $T/supp_v0116_20261012/N11 $T/ope3_20261012/N11 $T/parity_20261013/N11 Tcc_XY_Missing_20261017/fullQ/N11 Tcc_XY_Missing_20261017/stageB/half/N11
pack 12 $T/supp_v0116_20261012/N12 $T/ope3_20261012/N12 $T/parity_20261013/N12 $T/fullQ_mainchain_20261028/N12 $T/cross35p_N12 $T/parity_20261024/N12
ls Tcc_XY_Missing_20261017/stageB Tcc_XY_Missing_20261017/stageB/half 2>/dev/null | tr '\n' ' '
echo; ls $T/parity_20261013 | tr '\n' ' '; echo; ls $T/ope3_20261016 | tr '\n' ' '; echo
ls $T/parity_20261016 | tr '\n' ' '; echo
echo PULL_READY
