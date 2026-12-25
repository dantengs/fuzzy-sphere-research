#!/bin/bash
set -Eeuo pipefail
umask 077
root=$1
n=${SLURM_ARRAY_TASK_ID:?need dimension as array index}
[[ "$n" =~ ^(8|9|10|11)$ ]]
cd -- "$root"
printf -v nn '%02d' "$n"
nas=/archive/researcher/fuzzy_sphere/SO5DQCP/ckpt_le11_20261022
archive="$nas/SO5DQCP_N${nn}_ckpt_20261022.tar.zst"
checks="$root/config/restore_N$n.sha256"
test -s "$nas/N${nn}.VERIFIED" && test -r "$archive" && test -s "$checks"
mapfile -t source < "$root/config/restore_N$n.paths"
[[ "${#source[@]}" == 2 ]]
old="/nfs/work/researcher/${source[0]}"
mkdir -p -- "$root/restore/N$n"
attempt=$(mktemp -d "$root/restore/N$n/attempt.${SLURM_JOB_ID}.XXXXXX")
mkdir -- "$attempt/archive" "$attempt/run" "$attempt/run/blocks"
awk '{print $2}' "$checks" > "$attempt/members"
printf 'RESTORE_START N%s %s %s\n' "$n" "$archive" "$attempt"
time tar --zstd --extract --occurrence=1 --no-same-owner --no-same-permissions --file="$archive" --directory="$attempt/archive" --files-from="$attempt/members"
(cd "$attempt/archive"; sha256sum -c "$checks") > "$attempt/SHA256_CHECK.log"
overlay="$attempt/run"
arch_run="$attempt/archive/${source[0]}"
ln -s -- "$arch_run/targets" "$overlay/targets"
for f in manifest.toml spectrum.tsv summary.tsv; do
    if test -r "$old/$f"; then ln -s -- "$old/$f" "$overlay/$f"; fi
done
for metadata in "$arch_run"/blocks/*/eig.ckpt/sha256.txt; do
    key=$(basename "$(dirname "$(dirname "$metadata")")")
    original="$old/blocks/$key"
    test -r "$original/result.ckpt/payload.jls"
    mkdir -- "$overlay/blocks/$key" "$overlay/blocks/$key/eig.ckpt"
    ln -s -- "$original/result.ckpt" "$overlay/blocks/$key/result.ckpt"
    ln -s -- "$metadata" "$overlay/blocks/$key/eig.ckpt/sha256.txt"
done
basis="$attempt/archive/${source[1]}"
test -r "$basis/payload.jls"
python3 - "$old/coverage_run.toml" "$attempt/coverage_run.toml" "$overlay" "$basis" <<'PY'
from pathlib import Path
import re,sys
original,new,out,basis=sys.argv[1:]
text=Path(original).read_text(encoding='utf-8')
for key,value in [('out',out),('segment_checkpoint',basis)]:
    text,n=re.subn(r'^'+key+r' = "[^"]*"$',lambda _:f'{key} = "{value}"',text,flags=re.M)
    if n!=1: raise RuntimeError(f'cannot bind {key}: {n} matches')
Path(new).write_text(text,encoding='utf-8')
PY
printf '%s\n' "$attempt/coverage_run.toml" > "$root/restore/N$n/config.tmp.${SLURM_JOB_ID}"
mv -T -- "$root/restore/N$n/config.tmp.${SLURM_JOB_ID}" "$root/restore/N$n/config.verified"
printf 'RESTORE_VERIFIED N%s %s\n' "$n" "$attempt"
