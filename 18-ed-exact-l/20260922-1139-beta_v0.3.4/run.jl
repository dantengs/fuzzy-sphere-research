include(joinpath(@__DIR__,"src","MinimalCFT.jl"))
length(ARGS)==4 || error("Usage: run.jl DIRECT_TARGET_INPUT OUTPUT N COUPLING")
MinimalCFT.run_cft(abspath(ARGS[1]),abspath(ARGS[2]),parse(Int,ARGS[3]),parse(Float64,ARGS[4]))
