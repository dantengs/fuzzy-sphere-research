using LinearAlgebra, Random, Test, TOML
using FuzzySphereCore
import SO5DQCP
BLAS.set_num_threads(1)
function check(N,out)
    mkpath(out); results=Dict{String,Any}("N"=>N,"threads"=>Threads.nthreads())
    # Warm compilation on a smaller sector. Both timed builds use the same code;
    # the reference only disables the new short-lived recoupling cache.
    warm=SO5DQCP.build_sector(4);SO5DQCP.so5_casimir(warm)
    old=@timed SO5DQCP.build_sector(N;cache_recoupling=false)
    new=@timed SO5DQCP.build_sector(N;cache_recoupling=true)
    x=randn(MersenneTwister(57),old.value.dim);x/=norm(x)
    h0=SO5DQCP.hamiltonian(old.value,-.8904);h1=SO5DQCP.hamiltonian(new.value,-.8904)
    herr=norm(apply(h0,x)-apply(h1,x));@test herr==0
    c0=@timed SO5DQCP.so5_casimir(old.value;cache_recoupling=false)
    c1=@timed SO5DQCP.so5_casimir(new.value;cache_recoupling=true)
    cerr=norm(apply(c0.value,x)-apply(c1.value,x));@test cerr==0
    @test !haskey(task_local_storage(),:dqcp_assembly_ninej)
    for (name,a,b) in (("H",old,new),("C2",c0,c1))
        results[name]=Dict("uncached_seconds"=>a.time,"cached_seconds"=>b.time,"uncached_allocated_bytes"=>a.bytes,"cached_allocated_bytes"=>b.bytes)
    end
    results["full_H_action_difference"]=herr;results["full_C2_action_difference"]=cerr
    results["scope"]="Same optimized code, cache disabled/enabled; reference-first warms angular globals, so timing needs independent-process confirmation"
    open(joinpath(out,"recoupling.toml"),"w") do io;TOML.print(io,results;sorted=true);end
    TOML.print(stdout,results;sorted=true)
end
check(parse(Int,ARGS[1]),ARGS[2])
