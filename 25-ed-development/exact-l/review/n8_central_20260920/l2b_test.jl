include(joinpath(ARGS[1], "scripts", "load.jl"))
using LinearAlgebra, TOML
BLAS.set_num_threads(1)
include(joinpath(ARGS[1], "test", "test_n8_l2_witness.jl"))
for (q1, q2, ell) in ((0,0,0),(0,0,7),(0,0,12),(1,1,0),(1,1,7),(1,1,11))
    println((stage="N8_factorized_space_start",q1,q2,ell)); flush(stdout)
    elapsed = @elapsed result = N8W.measure_factorized_l2_space(8; two_L=2ell, q1, q2)
    record=Dict{String,Any}("N"=>8,"q1"=>q1,"q2"=>q2,"ell"=>ell,"wall_seconds"=>elapsed)
    for key in propertynames(result)
        value=getproperty(result,key)
        if value isa Union{Number,AbstractString,Bool}
            record[string(key)]=value
        elseif value isa Symbol
            record[string(key)]=string(value)
        end
    end
    record["source_sha256"]=Dict(string(k)=>v for (k,v) in pairs(result.source_sha256))
    path=joinpath(ARGS[2],"space_q$(q1)$(q2)_L$(ell).toml")
    open(path,"w") do io; TOML.print(io,record); end
    println((stage="N8_factorized_space_result",q1,q2,ell,status=result.status,
        l2_estimate=result.normalized_residual_bound_estimate,
        gram_estimate=result.isometry_gram_defect_estimate,elapsed)); flush(stdout)
    result.status == :estimate_within_tolerance || error("N8 space estimate exceeds tolerance")
    GC.gc()
end
