include(joinpath(ARGS[1], "src", "Tcc.jl"))
using .Tcc
println("LOADED ", Tcc.TCC_VERSION, " ", isdefined(Tcc, :lowest_deflated), " ", isdefined(Tcc, :column_fingerprints))
