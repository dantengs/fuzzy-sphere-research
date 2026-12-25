mapfile -t d < "$a/deps"
[[ ${#d[@]} = 5 && ${d[4]} = "r${N}mc" ]]
last=$base/jobs/${d[4]}/run
cp --reflink=auto "$last/raw.bin.paths" raw.bin.paths
cmp -s "$last/raw.bin.paths" raw.bin.paths
chmod 400 raw.bin.paths
"$P" -I -B -S "$src/ops/pool.py" solve
export OMP_NUM_THREADS=1
meter analysis "$P" -I -B "$src/mc/analysis.py" raw.bin estimate.json "$N"
test -s estimate.json
