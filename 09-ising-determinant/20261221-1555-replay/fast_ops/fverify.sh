mapfile -t d < "$a/deps"
[[ ${#d[@]} = 2 && ${d[0]} = "r${N}mc" ]]
meter audit "$P" -I -B "$src/mc/verify.py" "$base/jobs/${d[0]}/run" "$base/jobs/${d[1]}/run" "$N"
test -s verification.json
