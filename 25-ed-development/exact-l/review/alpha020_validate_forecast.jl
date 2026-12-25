include(joinpath(@__DIR__,"..","alpha_0.2.0","experiments","dqcp_sector_pipeline.jl"))
output=abspath(ARGS[1])
# Exercise actual cache growth on a small physical problem, without changing N10.
INITIAL_BUDGET["n4"]=Dict("descendant"=>48)
run_sector("dqcp",4,"descendant",output,-0.7;inline_analysis=false,create_basis=false,phase=:prefetch)
run_sector("dqcp",4,"descendant",output,-0.7;inline_analysis=false,create_basis=false,phase=:window)
standalone_analysis("dqcp",4,output,-0.7)
