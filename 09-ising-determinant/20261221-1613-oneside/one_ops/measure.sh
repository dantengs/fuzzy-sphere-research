mapfile -t d < "$a/deps"
[[ ${#d[@]} = 3 && ${d[2]} = r5mc && $N = 5 ]]
# The replay sees only the original one-particle paths. No ED or old estimates.
source_paths="$base/jobs/r5mc/run/raw.bin.paths"
cp --reflink=auto "$source_paths" raw.bin.paths
cmp -s "$source_paths" raw.bin.paths
chmod 400 raw.bin.paths
"$P" -I -B -S "$src/ops/pool.py" solve
export OMP_NUM_THREADS=1
meter analysis "$P" -I -B "$src/mc/analysis.py" raw.bin estimate.json "$N"
test -s estimate.json
