length(ARGS) == 1 || error("usage: parse_only.jl FILE")
Meta.parseall(read(ARGS[1], String))
println("JULIA_PARSE_OK")
