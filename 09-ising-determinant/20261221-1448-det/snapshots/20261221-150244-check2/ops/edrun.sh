meter ed "${jul[@]}" "$src/ed/run.jl" warm ref "$N"
test -s ref/reference.json
