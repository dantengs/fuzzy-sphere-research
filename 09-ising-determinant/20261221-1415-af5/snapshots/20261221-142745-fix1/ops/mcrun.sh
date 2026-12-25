b=$(head -1 "$a/deps")
meter mc "$base/jobs/$b/run/af5" raw.bin
test -s raw.bin
meter analysis "$P" -I -B "$src/mc/analysis.py" raw.bin estimate.json
test -s estimate.json
