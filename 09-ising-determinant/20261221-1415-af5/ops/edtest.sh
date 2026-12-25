meter test "${jul[@]}" "$src/ed/run.jl" selftest ref
test -s ref/selftest.ok
