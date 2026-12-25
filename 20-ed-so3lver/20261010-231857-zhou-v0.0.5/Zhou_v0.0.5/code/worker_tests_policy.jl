# Test the actual configuration function without loading numerical dependencies.
using Test
s=read(joinpath(@__DIR__,"sector_worker.jl"),String)
a=findfirst("function settings(",s).start;b=findfirst("function assemble_rows",s).start
include_string(Main,s[a:prevind(s,b)])
for name in ("ZHOU_BUILD_NATIVE","ZHOU_BUILD_BLAS","ZHOU_ACTION_THREADS","ZHOU_ACTION_GROUND","ZHOU_ACTION_CURRENT","ZHOU_ACTION_STRESS")
    pop!(ENV,name,nothing)
end
targets=[(name="ground",),(name="current",),(name="stress",)]
@test settings(12,"all",96,targets)["action_workers"]==Dict("ground"=>16,"current"=>64,"stress"=>32)
@test settings(12,"00",48,targets[[1,3]])["action_workers"]==Dict("ground"=>16,"stress"=>32)
@test settings(12,"01",48,targets[[2]])["action_workers"]==Dict("current"=>32)
small=settings(6,"01",1,targets[[2]])
@test small["build_native"]==small["build_blas"]==small["action_workers"]["current"]==1
ENV["ZHOU_ACTION_THREADS"]="4"
@test all(==(4),values(settings(12,"all",96,targets)["action_workers"]))
ENV["ZHOU_ACTION_CURRENT"]="8"
@test settings(12,"all",96,targets)["action_workers"]["current"]==8
ENV["ZHOU_ACTION_CURRENT"]="200"
@test_throws ErrorException settings(12,"all",96,targets)
println("WORKER_THREAD_POLICY_PASS")
