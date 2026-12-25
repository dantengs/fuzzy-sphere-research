#!/bin/bash
# Run the six targets sequentially with one config (local / single node), then summarize.
#   bash scripts/run_all_local.sh configs/test_N8.toml references/N8.toml LOGDIR
CONFIG=$1
REF=${2:-}
LOGDIR=${3:-logs}
mkdir -p "$LOGDIR"
cd "$(dirname "$0")/.."
OUT=$(python3 -c "import sys
try:
 import tomllib
except ModuleNotFoundError:
 import tomli as tomllib
print(tomllib.load(open('$CONFIG','rb'))['out'])")
for t in vacuum V T14 S current stress; do
  s=$(date +%s)
  python3 -m fsdmrg.run "$CONFIG" "$t" > "$LOGDIR/$t.log" 2>&1
  echo "$t rc=$? $(( $(date +%s) - s )) s"
done
python3 -m fsdmrg.summarize "$OUT" $REF
