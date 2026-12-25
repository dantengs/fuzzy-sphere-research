using Serialization, LinearAlgebra, TOML, SHA
BLAS.set_num_threads(1)
N=parse(Int,ARGS[1]);out=ARGS[2];expected=TOML.parsefile(ARGS[3]);records=Dict{String,Any}[]
for L in 0:2
    path=joinpath(out,"root_factors","root_factors_singlet_L$(L).jls")
    p=deserialize(path);p.N==N && p.L==L && p.representation==:singlet || error("Sector identity mismatch")
    cache_norm=Dict(k=>sum(abs2,A) for (k,A) in p.cache)
    blocks=Dict{Tuple{Int,Int},Vector{Any}}()
    for e in p.edges;push!(get!(() -> Any[],blocks,(e.source,e.target)),e);end
    function keys_for(e)
        s=p.source[e.source];t=p.target[e.target]
        ((t.k13,s.k13,t.power13,e.kinds[1],e.kinds[2]),(t.k24,s.k24,t.power24,e.kinds[3],e.kinds[4]))
    end
    observed=0.0
    for es in values(blocks), i in eachindex(es)
        e=es[i];ka,kb=keys_for(e)
        observed+=e.coefficient^2*cache_norm[ka]*cache_norm[kb]
        for j in 1:i-1
            f=es[j];kc,kd=keys_for(f)
            observed+=2*e.coefficient*f.coefficient*dot(p.cache[ka],p.cache[kc])*dot(p.cache[kb],p.cache[kd])
        end
    end
    theory=expected["N$(N)_L$(L)"];rel=abs(observed-theory)/max(theory,1)
    rel<2e-10 || error("Independent singlet root trace fails: N=$N L=$L relative=$rel")
    r=Dict("N"=>N,"L"=>L,"observed_FdagF_trace"=>observed,"exact_branching_trace"=>theory,
        "relative_error"=>rel,"duplicate_group_terms"=>length(p.edges)-length(blocks),
        "factor_sha256"=>bytes2hex(open(sha256,path)),"status"=>"PASS_ROOT_TRACE_NORMALIZATION",
        "scope"=>"Independent trace normalization from integer Kostant branching and universal C2 identity; not elementwise root CAR/phase verification, not root-kernel completeness")
    push!(records,r)
    open(joinpath(out,"singlet_root_trace_audit.toml"),"w") do io;TOML.print(io,Dict("cases"=>records));end
    println(r);flush(stdout);p=nothing;GC.gc()
end
