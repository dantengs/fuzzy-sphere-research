#!/bin/bash
# Independently stream-check all compact and D-by-k checkpoint payloads.
set -euo pipefail
[[ $# == 1 ]] || { echo "usage: audit_so5_n11_payload_sha.sh CHECKPOINT_DIR" >&2; exit 2; }
root=$1
digest() { sha256sum "$1" | cut -d' ' -f1; }
check() {
  local file=$1 receipt=$2
  [[ -s "$file" && -s "$receipt" ]]
  local actual expected
  actual=$(digest "$file")
  expected=$(cat "$receipt")
  [[ "$actual" == "$expected" ]] || {
    echo "SHA-256 mismatch: $file" >&2
    return 1
  }
  printf '%s' "$actual"
}
printf 'block\teig_payload_sha256\teig_index_sha256\tresult_sha256\n'
count=0
for block in "$root"/blocks/s*_s*_L*; do
  [[ -d "$block" ]] || continue
  name=${block##*/}
  eig=$(check "$block/eig.ckpt/payload.jls" "$block/eig.ckpt/sha256.txt")
  index=$(check "$block/eig.ckpt/index.jls" "$block/eig.ckpt/index.sha256.txt")
  result=$(check "$block/result_h.ckpt/payload.jls" "$block/result_h.ckpt/sha256.txt")
  printf '%s\t%s\t%s\t%s\n' "$name" "$eig" "$index" "$result"
  count=$((count + 1))
done
[[ $count == 18 ]] || { echo "Only $count result blocks were present" >&2; exit 1; }
