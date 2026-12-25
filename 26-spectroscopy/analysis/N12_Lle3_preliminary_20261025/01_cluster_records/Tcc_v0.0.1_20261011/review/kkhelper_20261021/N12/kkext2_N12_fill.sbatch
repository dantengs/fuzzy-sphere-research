#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=128 --hint=nomultithread --exclusive --mem=0
#SBATCH --nodelist=example-node-384-0
#SBATCH --time=2-00:00:00
#SBATCH --job-name=kkext2_N12_fill
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/kkhelper_20261021/N12/kkext2_N12_fill-%j.out
# Fill the two N12 kkext edges left by OOM-killed v1 jobs 5235/5236 (stale locks moved to N12_kkext.locks_stale_20261023).
# Same helper/config as kkext2_N12_big (5323); KKEXT_CHUNK=4 for memory margin on the 367 GiB node. Writes only under N12_kkext.
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; W=$B/review/kkhelper_20261021
source $B/env.sh
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" OPENBLAS_NUM_THREADS=1 KKEXT_CHUNK=4
CFG=$B/results/supp_v0116_20261012/N12a_v027.toml; EXT=$B/results/supp_v0116_20261012/N12_kkext
SRC="0,0,1;0,0,3;0,1,0;0,1,2"
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
echo "KKEXT2_JOB_START $(date -Is) $(hostname) helper_sha=$(sha256sum $W/kk_ext_helper_v2.jl | cut -c1-16)"
rc=0
for e in "0,0,3,3" "0,1,2,2"; do
  IFS=, read a b li lf <<< "$e"; key=ext_s${a}_s${b}_L${li}_to_L${lf}
  $T $JULIA --startup-file=no --project=$TCC_PROJECT --threads=128 $W/kk_ext_helper_v2.jl $CFG $EXT "$SRC" edges "$e" 2>&1 | grep -vE "^\[ Info" || rc=1
  # a kill (OOM) skips the helper's finally; drop only our own empty lock so a rerun is not blocked
  if [ ! -d $EXT/kk/edges/$key.ckpt ]; then rc=1; rmdir $EXT.locks/$key 2>/dev/null && echo "STALE_LOCK_CLEARED $key"; fi
done
ls $EXT/kk/edges
[ $rc = 0 ] && echo KKEXT2_JOB_DONE $(date -Is) || { echo KKEXT2_JOB_FAIL $(date -Is); exit 1; }