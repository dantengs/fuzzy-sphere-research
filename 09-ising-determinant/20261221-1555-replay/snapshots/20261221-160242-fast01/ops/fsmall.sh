mapfile -t d < "$a/deps"
[[ ${#d[@]} = 4 && ${d[3]} = "r${N}mc" ]]
meter selected "$base/jobs/${d[0]}/run/afdet" --audit "$N" "$base/jobs/${d[3]}/run/raw.bin.paths"
test -s audit.json
