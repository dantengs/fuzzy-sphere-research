mapfile -t d < "$a/deps"
[[ ${#d[@]} = 2 ]]
meter comparison_usage "$P" -I -B "$src/mc/compare.py" "$base/jobs/${d[0]}/run/estimate.json" "$base/jobs/${d[1]}/run/ref/reference.json" comparison.json
test -s comparison.json
