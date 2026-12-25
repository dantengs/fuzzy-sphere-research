b=$(head -1 "$a/deps")
meter test "$base/jobs/$b/run/afdet" --check "$N"
meter timing "$base/jobs/$b/run/afdet" --bench "$N"
test -s bench.json
