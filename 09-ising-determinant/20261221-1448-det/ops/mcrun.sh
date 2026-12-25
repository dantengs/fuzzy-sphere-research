b=$(head -1 "$a/deps")
meter mc "$base/jobs/$b/run/afdet" raw.bin "$N"
test -s raw.bin && test -s raw.bin.json && test -s raw.bin.paths || exit 66
export OMP_NUM_THREADS=1
meter analysis "$P" -I -B "$src/mc/analysis.py" raw.bin estimate.json "$N"
test -s estimate.json
