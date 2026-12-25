meter test "${jul[@]}" "$src/ed/run.jl" selftest ref "$N"
test -s ref/selftest.ok
