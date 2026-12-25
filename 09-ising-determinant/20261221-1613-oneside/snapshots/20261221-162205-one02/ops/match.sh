mapfile -t d < "$a/deps"
[[ ${#d[@]} = 4 && ${d[0]} = r5mc && ${d[1]} = "${1%match}measure" && ${d[2]} = r5ed && ${d[3]} = r5cmp && $N = 5 ]]
meter paired "$P" -I -B "$src/mc/paired.py" "$base/jobs/r5mc/run" "$base/jobs/${d[1]}/run" "$base/jobs/r5ed/run/ref/reference.json" "$base/jobs/r5cmp/run/comparison.json" "$N"
test -s paired.json
