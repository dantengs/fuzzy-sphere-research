include(joinpath(@__DIR__,"shared.jl"))
pairs=Dict(l=>pairmultiplet(8,l) for l in [1,3,5,7]);parents=parent_data(pairs,[1,3,5,7],ARGS[1])
ctx=SharedRecursion(pairs,parents,Dict{NTuple{4,Int},Dict{Int,Float64}}(),0,0)
# N8 shell, a six-particle prefix: compare demand-driven to original complete multiplets.
path=[3,1,4,1,3]
a=recursive_candidate(ctx,path,2)
b=couple_parallel(couple_parallel(pairs[3],3,pairs[1],1,4),4,pairs[1],1,3)[2]
err=sqrt(sum(abs2(get(a,s,0.)-get(b,s,0.)) for s in union(keys(a),keys(b))))
@assert err<2e-8
miss=ctx.misses;c=recursive_candidate(ctx,path,2)
@assert ctx.misses==miss && ctx.hits>0 && a==c
record=Dict("N"=>8,"scope"=>"N8 shell shared six-particle prefix, not full half-filling acceptance","recursive_vs_original_error"=>err,"cache_hits_second_use"=>ctx.hits,"cache_misses"=>ctx.misses,"cache_bytes"=>Base.summarysize(ctx.components))
open(joinpath(ARGS[1],"recursion_check.toml"),"w") do io;TOML.print(io,record);end;println(record)

