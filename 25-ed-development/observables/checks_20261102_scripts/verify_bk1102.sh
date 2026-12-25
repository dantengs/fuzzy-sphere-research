W=/nfs/work/researcher/backup_ssd_20261102
D=/archive/researcher/fuzzy_sphere/SO5DQCP/ssd_cleanup_20261102
cd /nfs/work/researcher
echo "== log anomalies"
grep -E -i 'FAIL|STOP|mismatch|skipped|too small|error' $W/logs/run.log | head -20
echo "lines: $(wc -l < $W/logs/run.log); first: $(head -1 $W/logs/run.log | cut -c1-60); last: $(tail -1 $W/logs/run.log)"
grep -c . $W/logs/run.out; grep -E -i 'error|warning|cannot|denied' $W/logs/run.out | sort | uniq -c | head
ls $D/BACKUP_COMPLETE && echo "BACKUP_COMPLETE present"
echo "== per unit"
nunit=0; nver=0; npr=0; freed=0; arch=0; src=0; badfiles=0
while IFS=$'\t' read -r -u 3 uid n b l m; do
  nunit=$((nunit+1)); A="$D/$n/$b/SO5DQCP_${n}_${b}_${l}.tar.zst"
  if [ -f "$A.VERIFIED" ]; then
    nver=$((nver+1))
    arch=$((arch + $(stat -c %s "$A")))
    s=$(grep -o 'bytes=[0-9]*' "$A.VERIFIED" | cut -d= -f2); src=$((src + ${s:-0}))
    # verified manifests: source manifest == archive read-back manifest (re-check from the kept copies)
    cmp -s $W/manifests/$uid.source.sha256 $W/manifests/$uid.archive.sha256 || { echo "MANIFEST DIFF $uid"; badfiles=$((badfiles+1)); }
  else
    echo "NOT VERIFIED: $uid ($m)"
  fi
  if [ "$m" != keep ]; then
    if [ -f "$W/logs/$uid.pruned.done" ]; then npr=$((npr+1)); f=$(grep -o 'freed_bytes=[0-9]*' $W/logs/$uid.pruned.done | cut -d= -f2); freed=$((freed + ${f:-0}));
    else echo "PRUNE NOT DONE: $uid ($m)"; fi
  fi
done 3< $W/units.tsv
echo "units=$nunit verified=$nver pruned_units=$npr manifest_mismatch=$badfiles"
awk -v a=$arch -v s=$src -v f=$freed 'BEGIN{printf "source %.1f GB -> archives %.1f GB on NAS; freed on SSD %.1f GB\n", s/2^30, a/2^30, f/2^30}'
echo "== prune units: what is left on SSD"
for d in Tcc_v0.0.1_20261011/results/cross35p_N12 Tcc_v0.0.1_20261011/results/stfig5_20261025 Tcc_v0.0.1_20261011/results/tableV_20261026 Tcc_v0.0.1_20261011/results/stfig5_T05b_20261026 Tcc_v0.0.1_20261011/results/N12_shadow_20261024; do
  if [ -e "$d" ]; then printf "  %-55s %8s  files=%s  >5MB=%s\n" "$d" "$(du -sh $d | cut -f1)" "$(find $d -type f | wc -l)" "$(find $d -type f -size +5M | wc -l)"; else echo "  $d: removed"; fi
done
echo "== keep units untouched (size now)"
du -sh Tcc_v0.0.1_20261011/results/supp_v0116_20261012/N12 Tcc_v0.0.1_20261011/results/ope3_20261012/N12 Zhou_v005_ParallelTune_20261006/inputs/N12 review/N10_windows_20261030 review/N10_exact_image_20261029 Tcc_XY_Lean_20261028 2>/dev/null
echo "== main chain still complete: big files vs its verified manifest"
M=$D/N12/Tcc-v0.2.7/SO5DQCP_N12_Tcc-v0.2.7_mainchain.tar.zst.source.sha256
miss=0; while read -r h p; do [ -e "$p" ] || miss=$((miss+1)); done < $M; echo "mainchain manifest files missing on SSD: $miss of $(wc -l < $M)"
echo "== NAS archive checksum spot check (3 small + main chain sha file present)"
for u in N05/Tcc-v0.2.7-runner3 Nmulti/blindpd Nmulti/XY-v1; do for a in $D/$u/*.tar.zst; do (cd $(dirname $a) && sha256sum -c --quiet $(basename $a).sha256 && echo "  ok $(basename $a)"); done; done
ls -la $D/N12/Tcc-v0.2.7/ | head
df -h /nfs/work /nfs/nas/backup | tail -2
du -sh $D
