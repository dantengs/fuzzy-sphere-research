#!/bin/bash
# v0.3.5 exports for the N12 preliminary blind analysis (login node; read-only on all production directories).
set -euo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; R=$B/results
W=/nfs/work/researcher/blind_pd_20261021; C=$W/code
OUT=$W/export_N12_20261025; REG=$W/review_v035/N10_reexport
test -e $OUT && { echo "FAIL exists $OUT"; exit 1; }
test -e $REG && { echo "FAIL exists $REG"; exit 1; }
cd $B && source env.sh
J="$JULIA --startup-file=no --threads=1"
sha256sum $C/export_kk_v035.jl $C/export_ope_edges.jl

# 1) exporter regression: v0.3.5 on the accepted N10 run must reproduce export/N10 apart from the new edge fields
mkdir -p $(dirname $REG)
$J $C/export_kk_v035.jl $R/supp_v027_20261016/N10 $REG
python3 - $W/export/N10 $REG <<'PY'
import json, sys, hashlib, os
a, b = (json.load(open(os.path.join(d, "meta.json"))) for d in sys.argv[1:3])
for m in (a, b):
    m.pop("exporter")
    for blk in m["blocks"].values():      # eig.ckpt of the N10 run was cleaned on 10-22 (now null); provenance only, never read
        blk.pop("eig_ckpt_sha", None)
    for e in m["edges"]:
        for k in ("source_colsha", "target_colsha", "bin_sha256"):
            e.pop(k, None)
ok = a == b
sha = lambda d, f: hashlib.sha256(open(os.path.join(d, f), "rb").read()).hexdigest()
bins = [e["bin"] for e in a["edges"]]
same = all(sha(sys.argv[1], f) == sha(sys.argv[2], f) for f in bins)
print("EXPORTER_REGRESSION_N10", "PASS" if ok and same else "FAIL", "meta_equal", ok, "bins_equal", same, len(bins))
sys.exit(0 if ok and same else 1)
PY

# 2) N12 exports
mkdir -p $OUT/kk $OUT/ope $OUT/physics/N12
$J $C/export_kk_v035.jl $R/N12_shadow_20261024 $OUT/kk/N12
$J $C/export_ope_edges.jl $R/fullQ_20261024/N12 $OUT/ope/N12
cp $R/fullQ_20261024/N12/xy_blocks_raw.csv $R/fullQ_20261024/N12/run_manifest.toml $R/fullQ_20261024/N12/export_verification.toml $OUT/ope/N12/
PH=$OUT/physics/N12
cp $R/parity_20261024/N12/parity.csv $R/parity_20261024/N12/parity_kk.csv $R/parity_20261024/N12/parity_summary.toml $PH/
cp $R/ope3_20261012/N12/ope3.toml $R/ope3_20261012/N12/ope3_named.csv $R/ope3_20261012/N12/ope3_phiphi_spin.csv $PH/
S=$R/N12_shadow_20261024
cp $S/coverage.toml $S/coverage_run.toml $S/manifest.toml $S/spectrum.tsv $S/SHADOW_MANIFEST.txt $PH/
cp $S/kk/run3888_channel_coverage.csv $S/kk/run3888_projected_states.csv $S/kk/ext_channel_coverage.csv $S/kk/ext_projected_states.csv $PH/
cat > $OUT/SOURCES.txt <<EOF
kk/N12        export_kk_v035.jl  $S   (shadow run: 3888 blocks + kkext 5442; (0,0) L3 has no L3->L4 edge)
ope/N12       export_ope_edges.jl $R/fullQ_20261024/N12   (job 5537, JOB_ALL_PASS)
physics/N12   parity  $R/parity_20261024/N12 (job 5441); ope3 $R/ope3_20261012/N12 (5425 edges); run files from $S
created $(date -Is) on $(hostname)
EOF
cd $OUT && find . -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS
cd $W && tar czf export_N12_20261025.tgz export_N12_20261025 && sha256sum export_N12_20261025.tgz | tee export_N12_20261025.tgz.sha256
echo "EXPORT_N12_DONE $(du -sh $OUT | cut -f1)"
