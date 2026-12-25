meter ed "${jul[@]}" "$src/ed/run.jl" warm ref
test -s ref/reference.json
