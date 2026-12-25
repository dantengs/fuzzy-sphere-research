mapfile -t d < "$a/deps"
[[ ${#d[@]} = 2 && "${d[0]}" == "${1%cmp}mc" && "${d[1]}" == "${1%cmp}ed" ]]
meter compare "$P" -I -B "$src/mc/compare.py" "$base/jobs/${d[0]}/run/estimate.json" "$base/jobs/${d[1]}/run/ref/reference.json" comparison.json "$N"
test -s comparison.json
