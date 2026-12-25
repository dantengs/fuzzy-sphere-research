# Continue the current run's initial spectrum before cross-sector anchors arrive.
include(joinpath(@__DIR__,"dqcp_sector_pipeline.jl"))
N=parse(Int,ARGS[1]);sector=ARGS[2];output=abspath(ARGS[3])
theta=parse(Float64,ARGS[4]);budget=parse(Int,ARGS[5])
get!(INITIAL_BUDGET,"n"*string(N),Dict{String,Any}())[sector]=budget
run_sector("dqcp",N,sector,output,theta;inline_analysis=false,create_basis=false,phase=:prefetch)
